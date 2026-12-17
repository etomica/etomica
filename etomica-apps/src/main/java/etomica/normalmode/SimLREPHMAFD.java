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
import etomica.units.Joule;
import etomica.units.Kelvin;
import etomica.units.Pascal;
import etomica.units.UnitRatio;
import etomica.util.Constants;
import etomica.util.ParameterBase;
import etomica.util.ParseArgs;
import etomica.util.random.RandomMersenneTwister;

import java.awt.*;

/**
 * LREP Cu simulation with an FCC crystal, using HMA elastic method.
 */
public class SimLREPHMAFD extends Simulation {
    public final CoordinateDefinition coordinateDefinition, coordinateDefinitionP, coordinateDefinitionM;
    public IntegratorMD integrator;
    public SpeciesGeneral species;
    public Box box, boxP, boxM;
    public Boundary boundary, boundaryP, boundaryM;
    public int[] nCells;
    public Basis basis, basisP, basisM;
    public Primitive primitive, primitiveP, primitiveM;
    public PotentialComputeEAM potentialMaster, potentialMasterP, potentialMasterM;

    public SimLREPHMAFD(int N, double T, double rho, double dt, double seed, Thermostat thermostat, double gamma, double deV) {
        super(Space.getInstance(3));
        if (seed != Double.POSITIVE_INFINITY) {
            int seedInt = (int) seed;
            setRandom(new RandomMersenneTwister(seedInt)); // random seed
            System.out.println("seed " + seedInt);
        }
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

        System.out.println("+++++++++ HMA: finite-difference +++++++++");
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

        AtomType sphereType = species.getLeafType();
        P2LREPV p2 = new P2LREPV();
        potentialMaster.setPairPotential(sphereType, sphereType, p2);
        P2LREPPhi pRho = new P2LREPPhi();
        potentialMaster.setRhoPotential(sphereType, pRho);
        EmbeddingSqrt f = new EmbeddingSqrt(1);
        potentialMaster.setEmbeddingPotential(sphereType, f);
        potentialMaster.init();// should not need to do this in MeterSolidHMAFD
        integrator.getEventManager().removeListener(nbrs);
        this.getController().addActivity(new ActivityIntegrate(integrator)); // for graphics

        //box+
        double rhop = rho / (1 + deV);
        double Lp = Math.pow(4.0/rhop, 1.0 / 3.0);
        boundaryP = new BoundaryRectangularPeriodic(space, nc * Lp);
        boxP = this.makeBox(boundaryP);
        boxP.setNMolecules(species, N);
        primitiveP = new PrimitiveCubic(space, nc * Lp);
        Basis basisFCCp = new BasisCubicFcc();
        basisP = new BasisBigCell(space, basisFCCp, nCells);
        coordinateDefinitionP = new CoordinateDefinitionLeaf(boxP, primitiveP, basisP, space);
        coordinateDefinitionP.initializeCoordinates(new int[]{1, 1, 1});
        NeighborListManager nbrsP = new NeighborListManager(this.getSpeciesManager(), boxP, 2, 7.8, BondingInfo.noBonding());
        nbrsP.setDoDownNeighbors(true); // needed for EAM
        potentialMasterP = new PotentialComputeEAM(getSpeciesManager(), boxP, nbrsP);
        potentialMasterP.doAllTruncationCorrection = false;
        potentialMasterP.setPairPotential(sphereType, sphereType, p2);
        potentialMasterP.setRhoPotential(sphereType, pRho);
        potentialMasterP.setEmbeddingPotential(sphereType, f);
        potentialMasterP.init();

        //box-
        double rhom = rho / (1 - deV);
        double Lm = Math.pow(4.0/rhom, 1.0 / 3.0);
        boundaryM = new BoundaryRectangularPeriodic(space, nc * Lm);
        boxM = this.makeBox(boundaryM);
        boxM.setNMolecules(species, N);
        primitiveM = new PrimitiveCubic(space, nc * Lm);
        Basis basisFCCm = new BasisCubicFcc();
        basisM = new BasisBigCell(space, basisFCCm, nCells);
        coordinateDefinitionM = new CoordinateDefinitionLeaf(boxM, primitiveM, basisM, space);
        coordinateDefinitionM.initializeCoordinates(new int[]{1, 1, 1});
        NeighborListManager nbrsM = new NeighborListManager(this.getSpeciesManager(), boxM, 2, 7.8, BondingInfo.noBonding());
        nbrsM.setDoDownNeighbors(true); // needed for EAM
        potentialMasterM = new PotentialComputeEAM(getSpeciesManager(), boxM, nbrsM);
        potentialMasterM.doAllTruncationCorrection = false;
        potentialMasterM.setPairPotential(sphereType, sphereType, p2);
        potentialMasterM.setRhoPotential(sphereType, pRho);
        potentialMasterM.setEmbeddingPotential(sphereType, f);
        potentialMasterM.init();

    }

    public static void main(String[] args) {
        final long startTime = System.currentTimeMillis();
        SimParams params = new SimParams();
        ParseArgs.doParseArgs(params, args);
        double seed = params.seed;
        int N = params.N;
        double rho = params.rho;
        double T = Kelvin.UNIT.toSim(params.T);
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
        double deV = params.deV;;
        double debeta = params.debeta;

        SimLREPHMAFD sim = new SimLREPHMAFD(N, T, rho, dt, seed, thermostat, gamma, deV);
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
            simGraphic.makeAndDisplayFrame("MD FCC EAM");
            return;
        }

        System.out.println();
        System.out.println("N " + N + "  V " + V + "  L " + Math.pow(V, 1.0 / 3.0));
        System.out.println("rho " + rho + "     T(K) " + params.T);
        System.out.println("steps " + steps + " stepsEq " + stepsEq + " stepsShort " + stepsShort);
        System.out.println("dt " + dt + "  debeta " + debeta + " deV " + deV);
        System.out.println("gV  " + params.gV + "   gVV  " + params.gVV);



        MeterSolidHMAFD meterElastic = new MeterSolidHMAFD(sim.space, sim.potentialMaster, sim.potentialMasterP, sim.potentialMasterM, sim.coordinateDefinition, T, elasticParams, debeta, deV);

        double x0 = meterElastic.getData().getValue(0);
        double x2 = meterElastic.getData().getValue(2);
        double x6 = meterElastic.getData().getValue(6);
        double uLat = x0;
        double pLat = x2 - rho * T;
        double bLat = x6 - rho * T + x2 * x2 * V / T;
        double uLatReal = 1e-3 * Constants.AVOGADRO * Joule.UNIT.fromSim(uLat);
        double pLatReal = 1e-9 * Pascal.UNIT.fromSim(pLat);
        double bLatReal = 1e-9 * Pascal.UNIT.fromSim(bLat);
        System.out.println();
        System.out.println("uLat " + uLatReal + " (kJ/mol)");
        System.out.println("pLat " + pLatReal + " (GPa)");
        System.out.println("bLat " + bLatReal + " (GPa)");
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
        System.out.println("uShift " + uShiftReal + "  " + errUshiftReal + "  cor  " + corUshift +  "  (kJ/mol)");
        System.out.println("pShift " + pShiftReal  + "  " + errPshiftReal + "  cor  " + corPshift +  "  (GPa)");

        //Production
        sim.getController().runActivityBlocking(new ActivityIntegrate(sim.integrator, steps));
        System.out.println();

        IData dataElasticAvg = accumulatorElastic.getData(accumulatorElastic.AVERAGE);
        IData dataElasticErr = accumulatorElastic.getData(accumulatorElastic.ERROR);
        IData dataElasticCor = accumulatorElastic.getData(accumulatorElastic.BLOCK_CORRELATION);
        IData dataElasticCov = accumulatorElastic.getData(accumulatorElastic.COVARIANCE);

        /** First Derivatives*/
        //Bulk
        double Uc    = dataElasticAvg.getValue(0) + uShift;
        double errUc = dataElasticErr.getValue(0);
        double corUc = dataElasticCor.getValue(0);
        double Um    = dataElasticAvg.getValue(1) + uShift;
        double errUm = dataElasticErr.getValue(1);
        double corUm = dataElasticCor.getValue(1);
        double Pc    = dataElasticAvg.getValue(2) + pShift;
        double errPc = dataElasticErr.getValue(2);
        double corPc = dataElasticCor.getValue(2);
        double Pm    = dataElasticAvg.getValue(3) + pShift;
        double errPm = dataElasticErr.getValue(3);
        double corPm = dataElasticCor.getValue(3);

        /** Second Derivatives*/
        // Cv = x - y^2
        // x = (x[4]*N)/N = x[4]
        // y^2 = (x[0]*N)^2/N/T2 = x[0]^2*N/T2
        // y = x[0] sqrt(N/T2)
        int nd = dataElasticAvg.getLength();
        double Cvc = dataElasticAvg.getValue(4) - dataElasticAvg.getValue(0) * dataElasticAvg.getValue(0) * N / T2;
        double Cvm = dataElasticAvg.getValue(5) - dataElasticAvg.getValue(1) * dataElasticAvg.getValue(1) * N / T2;
        double Bc = dataElasticAvg.getValue(6) + dataElasticAvg.getValue(2) * dataElasticAvg.getValue(2) * V / T;
        double Bm = dataElasticAvg.getValue(7) + dataElasticAvg.getValue(3) * dataElasticAvg.getValue(3) * V / T;
        // G = <x> - <y> * <z> / T^2
        // x = U*P/T2 ,  y=U  ,  z=P
        //x: x[8] , y: x[0]*N , z: x[2]
        double Gc = dataElasticAvg.getValue(8) - dataElasticAvg.getValue(0) * dataElasticAvg.getValue(2) * N / T2;
        double Gm = dataElasticAvg.getValue(9) - dataElasticAvg.getValue(1) * dataElasticAvg.getValue(3) * N / T2;

        //Errors in 2nd derivatives
        //errCvc
        double avgy = dataElasticAvg.getValue(0) * Math.sqrt(N / T2);
        double vary = dataElasticErr.getValue(0) * dataElasticErr.getValue(0) * N / T2;
        double varx = dataElasticErr.getValue(4) * dataElasticErr.getValue(4);
        double corxy = dataElasticCov.getValue(0 * nd + 4) / Math.sqrt(dataElasticCov.getValue(0 * nd + 0) * dataElasticCov.getValue(4 * nd + 4));
        double errCvc2 = varx + 4 * avgy * avgy * vary - 4 * avgy * Math.sqrt(varx * vary) * corxy;

        //errCvm
        avgy = dataElasticAvg.getValue(1) * Math.sqrt(N / T2);
        vary = dataElasticErr.getValue(1) * dataElasticErr.getValue(1) * N / T2;
        varx = dataElasticErr.getValue(5) * dataElasticErr.getValue(5);
        corxy = dataElasticCov.getValue(1 * nd + 5) / Math.sqrt(dataElasticCov.getValue(1 * nd + 1) * dataElasticCov.getValue(5 * nd + 5));
        double errCvm2 = varx + 4 * avgy * avgy * vary - 4 * avgy * Math.sqrt(varx * vary) * corxy;

        //errBc
        avgy = dataElasticAvg.getValue(2) * Math.sqrt(V / T);
        vary = dataElasticErr.getValue(2) * dataElasticErr.getValue(2) * V / T;
        varx = dataElasticErr.getValue(6) * dataElasticErr.getValue(6);
        corxy = dataElasticCov.getValue(2 * nd + 6) / Math.sqrt(dataElasticCov.getValue(2 * nd + 2) * dataElasticCov.getValue(6 * nd + 6));
        double errBc2 = varx + 4 * avgy * avgy * vary - 4 * avgy * Math.sqrt(varx * vary) * corxy;

        //errBm
        avgy = dataElasticAvg.getValue(3) * Math.sqrt(V / T);
        vary = dataElasticErr.getValue(3) * dataElasticErr.getValue(3) * V / T;
        varx = dataElasticErr.getValue(7) * dataElasticErr.getValue(7);
        corxy = dataElasticCov.getValue(3 * nd + 7) / Math.sqrt(dataElasticCov.getValue(3 * nd + 3) * dataElasticCov.getValue(7 * nd + 7));
        double errBm2 = varx + 4 * avgy * avgy * vary - 4 * avgy * Math.sqrt(varx * vary) * corxy;

        //errGc
        // G = <x> - <y> * <z>
        // x = U*P/T2 ,  y=U/T  ,  z=P/T
        //x: x[8] , y: x[0]*N/T , z: x[2]/T
        double avgz = dataElasticAvg.getValue(2) / T;
        double varz = dataElasticErr.getValue(2) * dataElasticErr.getValue(2) / T2;
        avgy = dataElasticAvg.getValue(0) * N / T;
        vary = dataElasticErr.getValue(0) * dataElasticErr.getValue(0) * N * N / T2;
        varx = dataElasticErr.getValue(8) * dataElasticErr.getValue(8);
        corxy = dataElasticCov.getValue(8 * nd + 0) / Math.sqrt(dataElasticCov.getValue(8 * nd + 8) * dataElasticCov.getValue(0 * nd + 0));
        double corxz = dataElasticCov.getValue(2 * nd + 0) / Math.sqrt(dataElasticCov.getValue(2 * nd + 2) * dataElasticCov.getValue(0 * nd + 0));
        double coryz = dataElasticCov.getValue(0 * nd + 2) / Math.sqrt(dataElasticCov.getValue(0 * nd + 0) * dataElasticCov.getValue(2 * nd + 2));
        double errGc2 = varx + avgz * avgz * vary + avgy * avgy * varz - 2 * avgz * Math.sqrt(varx * vary) * corxy
                      - 2 * avgy * Math.sqrt(varx * varz) * corxz + 2 * avgy * avgz * Math.sqrt(vary * varz) * coryz ;

        //Gm
        avgz = dataElasticAvg.getValue(3) / T;
        varz = dataElasticErr.getValue(3) * dataElasticErr.getValue(3) / T2;
        avgy = dataElasticAvg.getValue(1) * N / T;
        vary = dataElasticErr.getValue(1) * dataElasticErr.getValue(0) * N * N / T2;
        varx = dataElasticErr.getValue(9) * dataElasticErr.getValue(9);
        corxy = dataElasticCov.getValue(9 * nd + 1) / Math.sqrt(dataElasticCov.getValue(9 * nd + 9) * dataElasticCov.getValue(1 * nd + 1));
        corxz = dataElasticCov.getValue(3 * nd + 1) / Math.sqrt(dataElasticCov.getValue(3 * nd + 3) * dataElasticCov.getValue(1 * nd + 1));
        coryz = dataElasticCov.getValue(1 * nd + 3) / Math.sqrt(dataElasticCov.getValue(1 * nd + 1) * dataElasticCov.getValue(3 * nd + 3));
        double errGm2 = varx + avgz * avgz * vary + avgy * avgy * varz - 2 * avgz * Math.sqrt(varx * vary) * corxy
                - 2 * avgy * Math.sqrt(varx * varz) * corxz + 2 * avgy * avgz * Math.sqrt(vary * varz) * coryz ;


        // Unit conversion: U: kJ/mol & Cv: J/mol-K & P,B: GPa & Gv: MPa/K
        double UcReal = 1e-3 * Constants.AVOGADRO * Joule.UNIT.fromSim(Uc);
        double errUcReal = 1e-3 * Constants.AVOGADRO * Joule.UNIT.fromSim(errUc);
        double UmReal = 1e-3 * Constants.AVOGADRO * Joule.UNIT.fromSim(Um);
        double errUmReal = 1e-3 * Constants.AVOGADRO * Joule.UNIT.fromSim(errUm);
        double PcReal = 1e-9 * Pascal.UNIT.fromSim(Pc);
        double errPcReal = 1e-9 * Pascal.UNIT.fromSim(errPc);
        double PmReal = 1e-9 * Pascal.UNIT.fromSim(Pm);
        double errPmReal = 1e-9 * Pascal.UNIT.fromSim(errPm);

        UnitRatio cvUnit = new UnitRatio(Joule.UNIT, Kelvin.UNIT);
        double CvcReal = Constants.AVOGADRO * cvUnit.fromSim(Cvc);
        double errCvcReal = Constants.AVOGADRO * cvUnit.fromSim(Math.sqrt(errCvc2));
        double CvmReal = Constants.AVOGADRO * cvUnit.fromSim(Cvm);
        double errCvmReal = Constants.AVOGADRO * cvUnit.fromSim(Math.sqrt(errCvm2));
        double BcReal = 1e-9 * Pascal.UNIT.fromSim(Bc);
        double errBcReal = 1e-9 * Pascal.UNIT.fromSim(Math.sqrt(errBc2));
        double BmReal = 1e-9 * Pascal.UNIT.fromSim(Bm);
        double errBmReal = 1e-9 * Pascal.UNIT.fromSim(Math.sqrt(errBm2));
        UnitRatio gvUnit = new UnitRatio(Pascal.UNIT, Kelvin.UNIT);
        double GcReal = 1e-6 * gvUnit.fromSim(Gc);
        double GmReal = 1e-6 * gvUnit.fromSim(Gm);
        double errGcReal = 1e-6 * gvUnit.fromSim(Math.sqrt(errGc2));
        double errGmReal = 1e-6 * gvUnit.fromSim(Math.sqrt(errGm2));

        System.out.println("\n++++ First Derivatives ++++");
        System.out.println("Uc " + UcReal + "  " + errUcReal + "   cor " + corUc + " (kJ/mol)");
        System.out.println("Um " + UmReal + "  " + errUmReal + "   cor " + corUm + " (kJ/mol)");
        System.out.println("Pc " + PcReal + "  " + errPcReal + "   cor " + corPc + " (GPa)");
        System.out.println("Pm " + PmReal + "  " + errPmReal + "   cor " + corPm + " (GPa)");

        System.out.println("\n ++++ Second Derivatives ++++");
        System.out.println("Cvc " + CvcReal + "  " + errCvcReal + "  (J/mol-K)");
        System.out.println("Cvm " + CvmReal + "  " + errCvmReal  + "  (J/mol-K)");
        System.out.println("Bc " + BcReal + "  " + errBcReal + "  (GPa)");
        System.out.println("Bm " + BmReal + "  " + errBmReal + "  (GPa)");
        System.out.println("Gc " + GcReal + "  " + errGcReal + "  (MPa/K)");
        System.out.println("Gm " + GmReal + "  " + errGmReal + "  (MPa/K)");

        long endTime = System.currentTimeMillis();
        System.out.println("time (min) " + (endTime - startTime) / 1000.0 / 60.0);
        System.out.println();
    }

    public enum Thermostat {langevin, andersen};

    public static class SimParams extends ParameterBase {
        public double seed = Double.POSITIVE_INFINITY;
        public boolean isGraphic = !true;
        public double dt = 0.005;
        public int N = 500;
        public long steps = 1000;
        public double T = 300;
        public double rho = 0.08502338387498792;
        //EAM: DB - rho = 0.08502338387498792
        public double gV = 1.404500637647537;
        public double gVV = 3.131965483325428;
        //EAM: FB - rho=0.08502338387498792
        //        public double gV = 1.665191135820476;
        //        public double gVV = 1.744027161038234;
        public Thermostat thermostat = Thermostat.andersen;
        public double gamma = 10;
        public double debeta = 1e-4;
        public double deV   = 1e-4;
    }
}