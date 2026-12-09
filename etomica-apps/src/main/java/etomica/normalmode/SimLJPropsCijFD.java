package etomica.normalmode;

import etomica.action.activity.ActivityIntegrate;
import etomica.atom.AtomType;
import etomica.atom.IAtom;
import etomica.box.Box;
import etomica.data.*;
import etomica.data.history.HistoryCollapsingAverage;
import etomica.data.meter.MeterPotentialEnergyFromIntegrator;
import etomica.data.meter.MeterPressure;
import etomica.graphics.ColorScheme;
import etomica.graphics.DisplayPlot;
import etomica.graphics.SimulationGraphic;
import etomica.integrator.IntegratorLangevin;
import etomica.integrator.IntegratorMD;
import etomica.integrator.IntegratorVelocityVerlet;
import etomica.lattice.crystal.*;
import etomica.nbr.list.PotentialMasterList;
import etomica.potential.*;
import etomica.simulation.Simulation;
import etomica.space.*;
import etomica.species.SpeciesGeneral;
import etomica.util.ParameterBase;
import etomica.util.ParseArgs;
import etomica.util.random.RandomMersenneTwister;

import java.awt.*;

public class SimLJPropsCijFD extends Simulation {
    public CoordinateDefinitionLeaf coordinateDefinition, coordinateDefinitionP, coordinateDefinitionM;
    public IntegratorMD integrator;
    public Box box, boxP, boxM;
    public Boundary boundary, boundaryP, boundaryM;
    public int[] nCells;
    public Basis basis, basisP, basisM;
    public Primitive primitive, primitiveP, primitiveM;
    public PotentialMasterList potentialMaster, potentialMasterP, potentialMasterM;
    public P2SoftSphericalTruncated potential;
    public SpeciesGeneral species;

    public SimLJPropsCijFD(Space _space, int N, double rho, double T, double rc, double dt, double deV, boolean isSeed, Thermostat thermostat, double gamma) {
        super(_space);
        if (isSeed) setRandom(new RandomMersenneTwister(1)); // random seed
        species = SpeciesGeneral.monatomic(space, AtomType.simpleFromSim(this), true);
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

        potentialMaster = new PotentialMasterList(getSpeciesManager(), box, 2, rc, BondingInfo.noBonding());
        potentialMaster.doAllTruncationCorrection = false;

        System.out.println("+++++++++ HMA: finite-difference +++++++++");
        System.out.println("Thermoatst: " + thermostat);
        if (thermostat == Thermostat.andersen) {
            integrator = new IntegratorVelocityVerlet(potentialMaster, getRandom(), dt, T, box);
            integrator.setThermostatNoDrift(true);
            System.out.println("thermostat_interval: " + integrator.getThermostatInterval());
        } else if (thermostat == Thermostat.langevin) {
            integrator = new IntegratorLangevin(potentialMaster, random, dt, T, box, gamma);
            integrator.setThermostatNoDrift(false); // taken care inside HMA meter
            System.out.println("gamma: " + gamma);
        }

        integrator.setIsothermal(true);

        potential = new P2SoftSphericalTruncated(new P2LennardJones(), rc);
        AtomType sphereType = species.getLeafType();
        potentialMaster.setPairPotential(sphereType, sphereType, potential);
        potentialMaster.init(); // should not need to do this in MeterSolidHMAFD
        integrator.getEventManager().removeListener(potentialMaster);
        this.getController().addActivity(new ActivityIntegrate(integrator));

        potential.setTruncationRadius(0.6 * boundary.getBoxSize().getX(0));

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
        potentialMasterP = new PotentialMasterList(getSpeciesManager(), boxP, 2, rc * Lp / L, BondingInfo.noBonding());
        potentialMasterP.doAllTruncationCorrection = false;
        potentialMasterP.setPairPotential(sphereType, sphereType, potential);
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
        potentialMasterM = new PotentialMasterList(getSpeciesManager(), boxM, 2, rc * Lm / L, BondingInfo.noBonding());
        potentialMasterM.doAllTruncationCorrection = false;
        potentialMasterM.setPairPotential(sphereType, sphereType, potential);
        potentialMasterM.init();
    }

    public void initialize(long initSteps) {
        this.getController().runActivityBlocking(new ActivityIntegrate(this.integrator, initSteps));
    }

    public static void main(String[] args) {
        final long startTime = System.currentTimeMillis();
        SimLJPropsCijParam params = new SimLJPropsCijParam();
        ParseArgs.doParseArgs(params, args);
        double dt = params.dt;
        long steps = params.steps;
        long stepsEq = params.steps / 10;
        long stepsShort = params.steps / 10;
        Thermostat thermostat = params.thermostat;
        double gamma = params.gamma;

        int N = params.N;
        double rho = params.rho;
        double rc = params.rc;
        double dbeta = params.dbeta;
        double deV = params.deV;
        double T = params.T;
        double T2 = T * T;
        double gV = params.gV;
        double gVV = params.gVV;
        boolean isGraphic = params.isGraphic;
        boolean isSeed = params.isSeed;
        double[] elasticParams = new double[11];

        elasticParams[0] = gV;
        elasticParams[1] = gVV;

        final SimLJPropsCijFD sim = new SimLJPropsCijFD(Space.getInstance(3), N, rho, T, rc, dt, deV, isSeed, thermostat, gamma);
        double V = sim.box.getBoundary().volume();

        //uLat
        sim.integrator.reset();//uLat
        MeterPotentialEnergyFromIntegrator meterPE = new MeterPotentialEnergyFromIntegrator(sim.integrator);
        double uLat = meterPE.getDataAsScalar() / N;

        //pLat
        MeterPressure meterP = new MeterPressure(sim.box, sim.potentialMaster);
        meterP.setTemperature(0);//ZERO means NO ideal gas component!
        double pLat = meterP.getDataAsScalar();
        meterP.setTemperature(T);

        System.out.println("N " + N + " V " + V + " L " + Math.pow(V, 1.0 / 3.0));
        System.out.println("rho " + rho + " T " + T);
        System.out.println("rc " + rc);
        System.out.println("steps " + steps + " stepsEq " + stepsEq + " stepsShort " + stepsShort);
        System.out.println("dt " + dt);
        System.out.println("thermoatst: " + thermostat);
        System.out.println("isSeed " + isSeed);

        System.out.println("\nHMA Elastic Parameters");
        System.out.println("gV  " + params.gV + " gVV  " + params.gVV);

        System.out.println("\nFinite Difference Parameters");
        System.out.println("dbeta " + dbeta + " deV " + deV);

        System.out.println("\nLattice properties");
        System.out.println("uLat  " + uLat);
        System.out.println("pLat  " + pLat);

        if (isGraphic) {
            SimulationGraphic simGraphic = new SimulationGraphic(sim, SimulationGraphic.TABBED_PANE);
            simGraphic.setPaintInterval(sim.box, 1000);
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
            simGraphic.makeAndDisplayFrame(("LJ-FCC"));

            //PE
            DataSourceCountSteps timeSource = new DataSourceCountSteps(sim.integrator);
            AccumulatorHistory accPE = new AccumulatorHistory(new HistoryCollapsingAverage());
            accPE.setTimeDataSource(timeSource);
            DataPumpListener pumpPE = new DataPumpListener(meterPE, accPE, 10);
            sim.integrator.getEventManager().addListener(pumpPE);
            DisplayPlot historyPE = new DisplayPlot();
            accPE.setDataSink(historyPE.getDataSet().makeDataSink());
            historyPE.setLabel("PE");

            //Pressure
            AccumulatorHistory accP = new AccumulatorHistory(new HistoryCollapsingAverage());
            accP.setTimeDataSource(timeSource);
            DataPumpListener pumpP = new DataPumpListener(meterP, accP, 10);
            sim.integrator.getEventManager().addListener(pumpP);
            DisplayPlot historyP = new DisplayPlot();
            accP.setDataSink(historyP.getDataSet().makeDataSink());
            historyP.setLabel("P");

            simGraphic.add(historyPE);
            simGraphic.add(historyP);
            return;
        }

        MeterSolidHMAFD meterElastic = new MeterSolidHMAFD(sim.space, sim.potentialMaster,sim.potentialMasterP,sim.potentialMasterM, sim.coordinateDefinition, T, elasticParams, dbeta, deV);

        //Equilibration
        sim.initialize(stepsEq);

        int numBlocks = 100;
        int interval = 10;
        long blockSize = steps / (numBlocks * interval);
        if (blockSize == 0) blockSize = 1;
        System.out.println("block size " + blockSize + "  interval " + interval);

        AccumulatorAverageCovariance accumulatorElastic = new AccumulatorAverageCovariance(blockSize);
        DataPumpListener pumpElastic = new DataPumpListener(meterElastic, accumulatorElastic, interval);
        sim.integrator.getEventManager().addListener(pumpElastic);

        System.out.println("Short sim for Covariance  " + stepsShort + " steps");
        sim.getController().runActivityBlocking(new ActivityIntegrate(sim.integrator, stepsShort));

        IData dataElasticAvg0 = accumulatorElastic.getData(accumulatorElastic.AVERAGE);
        IData dataElasticErr0 = accumulatorElastic.getData(accumulatorElastic.ERROR);
        double uShift = dataElasticAvg0.getValue(1);
        double errUshift = dataElasticErr0.getValue(1);
        double pShift = dataElasticAvg0.getValue(3);
        double errPshift = dataElasticErr0.getValue(3);

        accumulatorElastic.reset();

        System.out.println("uShift  " + uShift + "  " + errUshift);
        System.out.println("pShift  " + pShift + "  " + errPshift);

        meterElastic.setShift(uShift, pShift);

// Production run ...
        sim.getController().runActivityBlocking(new ActivityIntegrate(sim.integrator, steps));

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
        int nd = dataElasticAvg.getLength();
        double Cvc = dataElasticAvg.getValue(4) - dataElasticAvg.getValue(0) * dataElasticAvg.getValue(0) / T2;
        double Cvm = dataElasticAvg.getValue(5) - dataElasticAvg.getValue(1) * dataElasticAvg.getValue(1) / T2;
        double Bc = dataElasticAvg.getValue(6) + dataElasticAvg.getValue(2) * dataElasticAvg.getValue(2) * V / T;
        double Bm = dataElasticAvg.getValue(7) + dataElasticAvg.getValue(3) * dataElasticAvg.getValue(3) * V / T;
        double Gc = dataElasticAvg.getValue(8) - dataElasticAvg.getValue(0) * dataElasticAvg.getValue(2) / T2;
        double Gm = dataElasticAvg.getValue(9) - dataElasticAvg.getValue(1) * dataElasticAvg.getValue(3) / T2;

        //Errors in 2nd derivatives
        //errCvc
        double avgy = dataElasticAvg.getValue(0) / T;
        double vary = dataElasticErr.getValue(0) * dataElasticErr.getValue(0) / T2;
        double varx = dataElasticErr.getValue(4) * dataElasticErr.getValue(4);
        double corxy = dataElasticCov.getValue(0 * nd + 4) / Math.sqrt(dataElasticCov.getValue(0 * nd + 0) * dataElasticCov.getValue(4 * nd + 4));
        double errCvc2 = varx + 4 * avgy * avgy * vary - 4 * avgy * dataElasticErr.getValue(0) * dataElasticErr.getValue(4) * corxy;

        //errCvm
        avgy = dataElasticAvg.getValue(1) / T;
        vary = dataElasticErr.getValue(1) * dataElasticErr.getValue(1) / T2;
        varx = dataElasticErr.getValue(5) * dataElasticErr.getValue(5);
        corxy = dataElasticCov.getValue(1 * nd + 5) / Math.sqrt(dataElasticCov.getValue(1 * nd + 1) * dataElasticCov.getValue(5 * nd + 5));
        double errCvm2 = varx + 4 * avgy * avgy * vary - 4 * avgy * dataElasticErr.getValue(1) / T * dataElasticErr.getValue(5) * corxy;

        //errBc
        avgy = dataElasticAvg.getValue(2) * Math.sqrt(V / T);
        vary = dataElasticErr.getValue(2) * dataElasticErr.getValue(2) * V / T;
        varx = dataElasticErr.getValue(6) * dataElasticErr.getValue(6);
        corxy = dataElasticCov.getValue(2 * nd + 6) / Math.sqrt(dataElasticCov.getValue(2 * nd + 2) * dataElasticCov.getValue(6 * nd + 6));
        double errBc2 = varx + 4 * avgy * avgy * vary - 4 * avgy * Math.sqrt(V / T) * dataElasticErr.getValue(2) * dataElasticErr.getValue(6) * corxy;

        //errBm
        avgy = dataElasticAvg.getValue(3) * Math.sqrt(V / T);
        vary = dataElasticErr.getValue(3) * dataElasticErr.getValue(3) * V / T;
        varx = dataElasticErr.getValue(7) * dataElasticErr.getValue(7);
        corxy = dataElasticCov.getValue(3 * nd + 7) / Math.sqrt(dataElasticCov.getValue(3 * nd + 3) * dataElasticCov.getValue(7 * nd + 7));
        double errBm2 = varx + 4 * avgy * avgy * vary - 4 * avgy * Math.sqrt(V / T) * dataElasticErr.getValue(3) * dataElasticErr.getValue(7) * corxy;

        //errGc
        // G = x - yz
        // x = U*P
        // y=U
        // z=P
        //x: 8
        //y: 0
        //z: 2
        double avgz = dataElasticAvg.getValue(2);
        double varz = dataElasticErr.getValue(2) * dataElasticErr.getValue(2);
        avgy = dataElasticAvg.getValue(0) / T;
        vary = dataElasticErr.getValue(0) * dataElasticErr.getValue(0) / T2;
        varx = dataElasticErr.getValue(8) * dataElasticErr.getValue(8);
        corxy = dataElasticCov.getValue(8 * nd + 0) / Math.sqrt(dataElasticCov.getValue(8 * nd + 8) * dataElasticCov.getValue(0 * nd + 0));
        double corxz = dataElasticCov.getValue(2 * nd + 0) / Math.sqrt(dataElasticCov.getValue(2 * nd + 2) * dataElasticCov.getValue(0 * nd + 0));
        double coryz = dataElasticCov.getValue(0 * nd + 2) / Math.sqrt(dataElasticCov.getValue(0 * nd + 0) * dataElasticCov.getValue(2 * nd + 2));
        double errGc2 = varx + avgz * avgz * vary + avgy * avgy * varz - 2 * avgz * Math.sqrt(varx * vary) * corxy
                - 2 * avgy * Math.sqrt(varx * varz) * corxz + 2 * avgy * avgz * Math.sqrt(vary * varz) * coryz;

        //Gm
        avgz = dataElasticAvg.getValue(3);
        varz = dataElasticErr.getValue(3) * dataElasticErr.getValue(3);
        avgy = dataElasticAvg.getValue(1) / T;
        vary = dataElasticErr.getValue(1) * dataElasticErr.getValue(1) / T2;
        varx = dataElasticErr.getValue(9) * dataElasticErr.getValue(9);
        corxy = dataElasticCov.getValue(9 * nd + 1) / Math.sqrt(dataElasticCov.getValue(9 * nd + 9) * dataElasticCov.getValue(1 * nd + 1));
        corxz = dataElasticCov.getValue(3 * nd + 1) / Math.sqrt(dataElasticCov.getValue(3 * nd + 3) * dataElasticCov.getValue(1 * nd + 1));
        coryz = dataElasticCov.getValue(1 * nd + 3) / Math.sqrt(dataElasticCov.getValue(1 * nd + 1) * dataElasticCov.getValue(3 * nd + 3));
        double errGm2 = varx + avgz * avgz * vary + avgy * avgy * varz - 2 * avgz * Math.sqrt(varx * vary) * corxy
                - 2 * avgy * Math.sqrt(varx * varz) * corxz + 2 * avgy * avgz * Math.sqrt(vary * varz) * coryz;


        System.out.println("\n++++ First Derivatives ++++");
        System.out.println("Uc " + Uc/N + " " + errUc/N + "   cor " + corUc);
        System.out.println("Um " + Um/N + " " + errUm/N + "   cor " + corUm);
        System.out.println("Pc " + Pc + " " + errPc + "   cor " + corPc);
        System.out.println("Pm " + Pm + " " + errPm + "   cor " + corPm);

        System.out.println("\n ++++ Second Derivatives ++++");
        System.out.println("Cvc " + Cvc/N + " " + Math.sqrt(errCvc2)/N);
        System.out.println("Cvm " + Cvm/N + " " + Math.sqrt(errCvm2)/N);
        System.out.println("Bc  " + Bc + " " + Math.sqrt(errBc2));
        System.out.println("Bm  " + Bm + " " + Math.sqrt(errBm2));
        System.out.println("Gc  " + Gc + " " + Math.sqrt(errGc2));
        System.out.println("Gm  " + Gm + " " + Math.sqrt(errGm2));

        long endTime = System.currentTimeMillis();
        System.out.println("\nTime (min)  " + (endTime - startTime) / 1000.0/60.0);
    }

    public enum Thermostat {langevin, andersen};

    public static class SimLJPropsCijParam extends ParameterBase {
        public double dt = 0.005;
        public int N = 500;
        public double rho = 1.0;
        public double T = 0.5;
        public double rc = 3.0;
        public long steps = 100000;
        public double gV = 3.094707617816900;
        public double gVV = -0.199514733065326;
        public double dbeta = 1e-5;
        public double deV   = 1e-5;
        public boolean isGraphic = false;
        public boolean isSeed = false;
        public Thermostat thermostat = Thermostat.langevin;
        public double gamma = 10;

    }
}