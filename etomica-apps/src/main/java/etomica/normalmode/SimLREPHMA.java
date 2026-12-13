/* This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at http://mozilla.org/MPL/2.0/. */
package etomica.normalmode;

import etomica.action.activity.ActivityIntegrate;
import etomica.atom.AtomType;
import etomica.atom.IAtom;
import etomica.box.Box;
import etomica.chem.elements.Copper;
import etomica.data.AccumulatorAverageCovariance;
import etomica.data.DataPumpListener;
import etomica.data.DataSourceCountSteps;
import etomica.data.IData;
import etomica.data.types.DataGroup;
import etomica.graphics.ColorScheme;
import etomica.graphics.DisplayTextBox;
import etomica.graphics.SimulationGraphic;
import etomica.integrator.IntegratorLangevin;
import etomica.integrator.IntegratorMD;
import etomica.integrator.IntegratorVelocityVerlet;
import etomica.lattice.crystal.Basis;
import etomica.lattice.crystal.BasisCubicFcc;
import etomica.lattice.crystal.Primitive;
import etomica.lattice.crystal.PrimitiveCubic;
import etomica.nbr.list.NeighborListManager;
import etomica.potential.BondingInfo;
import etomica.potential.EmbeddingSqrt;
import etomica.potential.P2LREPPhi;
import etomica.potential.P2LREPV;
import etomica.potential.compute.PotentialComputeEAM;
import etomica.simulation.Simulation;
import etomica.space.Boundary;
import etomica.space.BoundaryRectangularPeriodic;
import etomica.space.Space;
import etomica.species.SpeciesGeneral;
import etomica.units.*;
import etomica.util.Constants;
import etomica.util.ParameterBase;
import etomica.util.ParseArgs;
import etomica.util.random.RandomMersenneTwister;

import java.awt.*;

import static etomica.util.Constants.BOLTZMANN_K;

/**
 * LREP Cu simulation with an FCC crystal, using HMA elastic method.
 */
public class SimLREPHMA extends Simulation {
    public final CoordinateDefinition coordinateDefinition;
    public IntegratorMD integrator;
    public SpeciesGeneral species;
    public Box box;
    public Boundary boundary;
    public int[] nCells;
    public Basis basis;
    public Primitive primitive;
    public PotentialComputeEAM potentialMaster;

    public SimLREPHMA(int N, double T, double rho, double dt, boolean isSeed, Thermostat thermostat, double gamma) {
        super(Space.getInstance(3));
        if (isSeed) setRandom(new RandomMersenneTwister(1)); // random seed
        species = SpeciesGeneral.monatomic(space, AtomType.element(Copper.INSTANCE), true);
        addSpecies(species);
        double L = Math.pow(4.0 / rho, 1.0 / 3.0);
        int nc = (int) Math.round(Math.pow(N / 4.0, 1.0 / 3.0));
        boundary = new BoundaryRectangularPeriodic(space, nc * L);
        box = this.makeBox(boundary);
        box.setNMolecules(species, N);
        primitive = new PrimitiveCubic(space, nc * L);
        nCells = new int[]{nc, nc, nc};
        Basis basisFCC = new BasisCubicFcc();
        basis = new BasisBigCell(space, basisFCC, nCells);

        coordinateDefinition = new CoordinateDefinitionLeaf(box, primitive, basis, space);
        coordinateDefinition.initializeCoordinates(new int[]{1, 1, 1});

        NeighborListManager nbrs = new NeighborListManager(this.getSpeciesManager(), box, 2, 7.8, BondingInfo.noBonding());
        nbrs.setDoDownNeighbors(true); // needed for EAM
        potentialMaster = new PotentialComputeEAM(getSpeciesManager(), box, nbrs);
        potentialMaster.doAllTruncationCorrection = false;

        System.out.println("+++++++++ HMA: analytic +++++++++");
        System.out.println("Units: L (Ang), T(K), ");
        System.out.println("Thermoatst " + thermostat);
        if (thermostat == Thermostat.andersen) {
            integrator = new IntegratorVelocityVerlet(potentialMaster, random, dt, T, box);
            integrator.setThermostatNoDrift(true);
            System.out.println("thermostat_interval " + integrator.getThermostatInterval());
        } else if (thermostat == Thermostat.langevin) {
            integrator = new IntegratorLangevin(potentialMaster, random, dt, T, box, gamma);
            integrator.setThermostatNoDrift(false); // taken care inside HMA meter
            System.out.println("gamma " + gamma);
        }

        integrator.setIsothermal(true);


        AtomType leafType = species.getLeafType();
        P2LREPV p2 = new P2LREPV();
        potentialMaster.setPairPotential(leafType, leafType, p2);
        P2LREPPhi pRho = new P2LREPPhi();
        potentialMaster.setRhoPotential(leafType, pRho);
        EmbeddingSqrt f = new EmbeddingSqrt(1);
        potentialMaster.setEmbeddingPotential(leafType, f);

        potentialMaster.init();// should not need to do this in MeterSolidHMAFD
        integrator.getEventManager().removeListener(nbrs);
        this.getController().addActivity(new ActivityIntegrate(integrator)); // for graphics
    }

    public static void main(String[] args) {
        final long startTime = System.currentTimeMillis();
        SimParams params = new SimParams();
        ParseArgs.doParseArgs(params, args);
        boolean isSeed = params.isSeed;
        int N = params.N;
        double rho = params.rho;
        double T = Kelvin.UNIT.toSim(params.TK);
        double T2 = T * T;
        boolean isGraphic = params.isGraphic;
        long steps = params.steps;
        long stepsEq = params.steps / 10;
        long stepsShort = params.steps / 10;
        Thermostat thermostat = params.thermostat;
        double gamma = params.gamma;
        double dt = params.dt;
        double[] elasticParams = new double[2];
        elasticParams[0] = params.gV;
        elasticParams[1] = params.gVV;

        SimLREPHMA sim = new SimLREPHMA(N, T, rho, dt, isSeed, thermostat, gamma);
        double V = sim.box.getBoundary().volume();

        if (isGraphic) {
            SimulationGraphic simGraphic = new SimulationGraphic(sim, SimulationGraphic.TABBED_PANE);
            simGraphic.setPaintInterval(sim.box, 1);
            ColorScheme colorScheme = new ColorScheme() {
                protected Color[] allColors;

                public Color getAtomColor(IAtom a) {
                    if (allColors == null) {
                        allColors = new Color[768];
                        for (int i = 0; i < 256; i++) {
                            allColors[i] = new Color(255 - i, i, 0);
                        }
                        for (int i = 0; i < 256; i++) {
                            allColors[i + 256] = new Color(0, 255 - i, i);
                        }
                        for (int i = 0; i < 256; i++) {
                            allColors[i + 512] = new Color(i, 0, 255 - i);
                        }
                    }
                    return allColors[(2 * a.getLeafIndex()) % 768];
                }
            };
            simGraphic.getDisplayBox(sim.box).setColorScheme(colorScheme);

            DisplayTextBox timer = new DisplayTextBox();
            DataSourceCountSteps counter = new DataSourceCountSteps(sim.integrator);
            DataPumpListener counterPump = new DataPumpListener(counter, timer, 100);
            sim.integrator.getEventManager().addListener(counterPump);
            simGraphic.getPanel().controlPanel.add(timer.graphic());
            simGraphic.makeAndDisplayFrame("MD FCC LJ");
            return;
        }

        System.out.println();
        System.out.println("isSeed " + isSeed);
        System.out.println("N " + N + "     V " + V + "     L " + Math.pow(V, 1.0 / 3.0));
        System.out.println("rho " + rho + "     T(K) " + params.TK);
        System.out.println("steps " + steps + " stepsEq " + stepsEq + " stepsShort " + stepsShort);
        System.out.println("dt " + dt);
        System.out.println("gV  " + params.gV + "   gVV  " + params.gVV);
        double kB = Constants.BOLTZMANN_K;
        System.out.println("kB " + kB);

        MeterSolidHMA meterElasticLat = new MeterSolidHMA(sim.getSpace(), sim.potentialMaster, sim.coordinateDefinition, elasticParams, T);
        double uLat = sim.potentialMaster.computeAll(true, meterElasticLat);
        uLat = 1e-3 * Constants.AVOGADRO * Joule.UNIT.fromSim(uLat);
        double pLat = sim.potentialMaster.getLastVirial() / 3.0 / V;
        pLat = -1e-9 * Pascal.UNIT.fromSim(pLat);
        double bLat = sim.potentialMaster.getLastVirial2() / V;
        bLat = 1e-9 * Pascal.UNIT.fromSim(bLat);
        System.out.println();
        System.out.println("uLat " + uLat / N  + " (kJ/mol)");
        System.out.println("pLat " + pLat + " (GPa)");
        System.out.println("bLat " + bLat + " (GPa)");
        System.out.println();

        int numBlocks = 100;
        int interval = 10;
        long blockSize = steps / (numBlocks * interval);
        if (blockSize == 0) blockSize = 1;

        System.out.println("equilibration " + stepsEq + "  production " + steps + "  dt(ps) " + dt);
        System.out.println("block size " + blockSize + "  interval " + interval);

        //Initialization
        sim.getController().runActivityBlocking(new ActivityIntegrate(sim.integrator, stepsEq));
        System.out.println("Done with "+ stepsEq +" steps of equilibration");


        final AccumulatorAverageCovariance accumulatorElastic = new AccumulatorAverageCovariance(blockSize);

        MeterSolidHMA meterElastic = new MeterSolidHMA(sim.getSpace(), sim.potentialMaster, sim.coordinateDefinition, elasticParams, T);
        DataPumpListener pumpElastic = new DataPumpListener(meterElastic, accumulatorElastic, interval);
        sim.integrator.getEventManager().addListener(pumpElastic);

        System.out.println("Short sim for Covariance " + stepsShort + " steps");
        sim.getController().runActivityBlocking(new ActivityIntegrate(sim.integrator, stepsShort));
        System.out.println("Done with "+ stepsShort +" steps of short run ... ");

        IData dataElasticAvg0 = accumulatorElastic.getData(accumulatorElastic.AVERAGE);
        IData dataElasticErr0 = accumulatorElastic.getData(accumulatorElastic.ERROR);
        IData dataElasticCor0 = accumulatorElastic.getData(accumulatorElastic.BLOCK_CORRELATION);
        double uShift = dataElasticAvg0.getValue(1);
        double errUshift = dataElasticErr0.getValue(1);
        double corUshift = dataElasticCor0.getValue(1);
        double pShift = dataElasticAvg0.getValue(3);
        double errPshift = dataElasticErr0.getValue(3);
        double corPshift = dataElasticCor0.getValue(3);

        accumulatorElastic.reset();

        meterElastic.setShift(uShift, pShift);

        double uShiftReal = 1e-3 * Constants.AVOGADRO * Joule.UNIT.fromSim(uShift);
        double errUshiftReal = 1e-3 * Constants.AVOGADRO * Joule.UNIT.fromSim(errUshift);
        double pShiftReal = 1e-9 * Pascal.UNIT.fromSim(pShift);
        double errPshiftReal = 1e-9 * Pascal.UNIT.fromSim(errPshift);

        System.out.println();
        System.out.println("uShift " + uShiftReal / N + "  " + errUshiftReal / N + "  cor: " + corUshift +  "  (kJ/mol)");
        System.out.println("pShift " + pShiftReal  + "  " + errPshiftReal + "  cor: " + corPshift +  "  (GPa)");

        //Production
        sim.getController().runActivityBlocking(new ActivityIntegrate(sim.integrator, steps));
        System.out.println();

        DataGroup data = (DataGroup)accumulatorElastic.getData();
        IData dataElasticAvg = data.getData(accumulatorElastic.AVERAGE.index);
        IData dataElasticErr = data.getData(accumulatorElastic.ERROR.index);
        IData dataElasticCor = data.getData(accumulatorElastic.BLOCK_CORRELATION.index);
        IData dataElasticCov = data.getData(accumulatorElastic.COVARIANCE.index);

        /** First Derivatives*/
        double Uc = dataElasticAvg.getValue(0) + uShift;
        double errUc = dataElasticErr.getValue(0);
        double corUc = dataElasticCor.getValue(0);

        double Um = dataElasticAvg.getValue(1) + uShift;
        double errUm = dataElasticErr.getValue(1);
        double corUm = dataElasticCor.getValue(1);

        double Pc = dataElasticAvg.getValue(2) + pShift;
        double errPc = dataElasticErr.getValue(2);
        double corPc = dataElasticCor.getValue(2);

        double Pm = dataElasticAvg.getValue(3) + pShift;
        double errPm = dataElasticErr.getValue(3);
        double corPm = dataElasticCor.getValue(3);

        //Unit conversion: kJ/mol and GOa
        double UcReal = 1e-3 * Constants.AVOGADRO * Joule.UNIT.fromSim(Uc);
        double errUcReal = 1e-3 * Constants.AVOGADRO * Joule.UNIT.fromSim(errUc);
        double UmReal = 1e-3 * Constants.AVOGADRO * Joule.UNIT.fromSim(Um);
        double errUmReal = 1e-3 * Constants.AVOGADRO * Joule.UNIT.fromSim(errUm);
        double PcReal = 1e-9 * Pascal.UNIT.fromSim(Pc);
        double errPcReal = 1e-9 * Pascal.UNIT.fromSim(errPc);
        double PmReal = 1e-9 * Pascal.UNIT.fromSim(Pm);
        double errPmReal = 1e-9 * Pascal.UNIT.fromSim(errPm);

        System.out.println("\n++++ First Derivatives ++++");
        System.out.println("Uc " + UcReal / N + " " + errUcReal / N + "   cor " + corUc + " (kJ/mol)");
        System.out.println("Um " + UmReal / N + " " + errUmReal / N + "   cor " + corUm + " (kJ/mol)");
        System.out.println("Pc " + PcReal + " " + errPcReal + "   cor " + corPc + " GPa");
        System.out.println("Pm " + PmReal + " " + errPmReal + "   cor " + corPm + " GPa");





        /** Second Derivatives*/
        int nd = dataElasticAvg.getLength();
        double varUc = dataElasticCov.getValue(0 * (nd + 1));
        double varUm = dataElasticCov.getValue(1 * (nd + 1));
        double varPc = dataElasticCov.getValue(2 * (nd + 1));
        double varPm = dataElasticCov.getValue(3 * (nd + 1));
        double covUPc = dataElasticCov.getValue(0 * nd + 2);
        double covUPm = dataElasticCov.getValue(1 * nd + 3);

        double Cvc = dataElasticAvg.getValue(4) - dataElasticAvg.getValue(0) * dataElasticAvg.getValue(0) / T2;
        double Cvm = dataElasticAvg.getValue(5) - dataElasticAvg.getValue(1) * dataElasticAvg.getValue(1) / T2;
        double Bc = dataElasticAvg.getValue(6) + dataElasticAvg.getValue(2) * dataElasticAvg.getValue(2) * V / T;
        double Bm = dataElasticAvg.getValue(7) + dataElasticAvg.getValue(3) * dataElasticAvg.getValue(3) * V / T;
        double Gc = dataElasticAvg.getValue(8) - dataElasticAvg.getValue(0) * dataElasticAvg.getValue(2) / T2;
        double Gm = dataElasticAvg.getValue(9) - dataElasticAvg.getValue(1) * dataElasticAvg.getValue(3) / T2;

        //Unit conversion: kJ/mol and GOa
        UnitRatio cvUnit = new UnitRatio(Joule.UNIT, Kelvin.UNIT);
        UnitRatio gvUnit = new UnitRatio(Pascal.UNIT, Kelvin.UNIT);
        Cvc = Constants.AVOGADRO * cvUnit.fromSim(Cvc);
        Cvm = Constants.AVOGADRO * cvUnit.fromSim(Cvm);
        Bc = 1e-9 * Pascal.UNIT.fromSim(Bc);
        Bm = 1e-9 * Pascal.UNIT.fromSim(Bm);
        Gc = 1e-9 * gvUnit.fromSim(Gc);
        Gm = 1e-9 * gvUnit.fromSim(Gm);

        System.out.println("\n ++++ Second Derivatives ++++");
        System.out.println("Cvc " + Cvc / N + "  (J/mol-K)");
        System.out.println("Cvm " + Cvm / N + "  (J/mol-K)");
        System.out.println("Bc " + Bc + "  (GPa)");
        System.out.println("Bm " + Bm + "  (GPa)");
        System.out.println("Gc " + Gc + "  (GPa/K)");
        System.out.println("Gm " + Gm + "  (GPa/K)");

        System.out.println();

        long endTime = System.currentTimeMillis();
        System.out.println("time (min) " + (endTime - startTime) / 1000.0 / 60.0);
    }

    public enum Thermostat {langevin, andersen};

    public static class SimParams extends ParameterBase {
        public boolean isGraphic = !true;
        public double dt = 0.002;
        public int N = 864;
        public long steps = 5000;
        public double TK = 10;
        public double rho = 0.08502338387498792;

        //EAM: DB - rho = 0.08502338387498792
//        public double gV = 1.404500637647537;
//        public double gVV = 3.131965483325428;

        //EAM: FB - rho=0.08502338387498792
        public double gV = 1.665191135820476;
        public double gVV = 1.744027161038234;

        public boolean isSeed = false;
        public Thermostat thermostat = Thermostat.andersen;
        public double gamma = 10;
    }
}