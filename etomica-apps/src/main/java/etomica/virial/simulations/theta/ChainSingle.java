/* This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at http://mozilla.org/MPL/2.0/. */

package etomica.virial.simulations.theta;

import etomica.action.activity.ActivityIntegrate;
import etomica.atom.AtomType;
import etomica.atom.IAtom;
import etomica.config.ConformationLinear;
import etomica.data.AccumulatorAverageFixed;
import etomica.data.DataPumpListener;
import etomica.data.IData;
import etomica.data.meter.MeterRadiusGyration;
import etomica.data.types.DataGroup;
import etomica.graphics.DisplayBox;
import etomica.graphics.DisplayBoxCanvasG3DSys;
import etomica.graphics.SimulationGraphic;
import etomica.integrator.IntegratorMC;
import etomica.integrator.mcmove.MCMoveStepTracker;
import etomica.molecule.IMoleculeList;
import etomica.potential.*;
import etomica.potential.compute.*;
import etomica.simulation.Simulation;
import etomica.space.BoundaryRectangularNonperiodic;
import etomica.space.Space;
import etomica.space.Vector;
import etomica.space3d.Space3D;
import etomica.species.ISpecies;
import etomica.species.SpeciesBuilder;
import etomica.species.SpeciesManager;
import etomica.units.Pixel;
import etomica.util.ParameterBase;
import etomica.util.ParseArgs;
import etomica.util.collections.IntArrayList;
import etomica.virial.mcmove.MCMoveClusterAngle;
import etomica.data.IDataSource;

import java.awt.*;
import java.util.ArrayList;
import java.util.List;
import java.io.FileWriter;
import etomica.zeno.MeterZENO;
import etomica.zeno.MeterZENO2;
import etomica.zeno.WalkerExterior;

/**
 * Single-molecule calculations for input into theta temperature calculations
 */
public class ChainSingle {

    private static int[] MeterRadiusGyration;

    public static void main(String[] args) {
        VirialChainParams params = new VirialChainParams();
        if (args.length > 0) {
            ParseArgs.doParseArgs(params, args);
        } else {
            params.nSpheres = 128;
            params.temperature = 4; //.42304894079030;
            params.kBend = 0;
            params.numSteps = 1000000;
        }
        int nSpheres = params.nSpheres;
        double temperature = params.temperature;
        long steps = params.numSteps;
        double eFENE = params.eFENE;
        double rc = params.rc;
        double bondLength = params.bondLength;
        double kBend = params.kBend;
        boolean ideal = params.ideal;

        if (ideal) {
            eFENE = 0;
            temperature = 1;
            kBend = 0;
        }

        Space space = Space3D.getInstance();

        ConformationLinear conf = new ConformationLinear(Space3D.getInstance(), bondLength, new double[]{0,Math.PI/2});
        AtomType type = AtomType.simple("A");
        ISpecies species = new SpeciesBuilder(Space3D.getInstance())
                .addCount(type, nSpheres)
                .withConformation(conf).build();
        SpeciesManager sm = new SpeciesManager.Builder().addSpecies(species).build();

        PotentialMoleculePair pTarget = new PotentialMoleculePair(space, sm);
        if (ideal) {
            pTarget  = new PotentialMoleculePair(space, sm) {
                public double energy(IMoleculeList molecules) {
                    return 0;
                }
            };
        }
        System.out.println(nSpheres+"-mer chain at T = "+temperature);
        System.out.println("Bond length: "+bondLength+"  with eFENE "+eFENE);
        if (kBend == Double.POSITIVE_INFINITY) System.out.println("Rigid bond angles");
        else if (kBend == 0) System.out.println("Flexible bond angles");
        else System.out.println("Bond angle bend constant: "+kBend);
        if (rc>0 && rc<Double.POSITIVE_INFINITY) System.out.println("LJ truncated at "+rc+" with "+params.truncation);
        else System.out.println("LJ untruncated");
        IPotential2 p2 = new P2LennardJones(1, 1);
        if (rc > 0 && rc < Double.POSITIVE_INFINITY) {
            if (params.truncation == TruncationChoice.SIMPLE) {
                p2 = new P2SoftSphericalTruncated(p2, rc);
            }
            else if (params.truncation == TruncationChoice.SHIFT){
                p2 = new P2SoftSphericalTruncatedShifted(p2, rc);
            }
            else if (params.truncation == TruncationChoice.FORCESHIFT) {
                p2 = new P2SoftSphericalTruncatedForceShifted(p2, rc);
            }
        }
        if (!ideal) pTarget.setAtomPotential(type, type, p2);

        PotentialMasterBonding.FullBondingInfo bondingInfo = new PotentialMasterBonding.FullBondingInfo(sm) {
            @Override
            public boolean skipBondedPair(boolean isPureAtoms, IAtom iAtom, IAtom jAtom) {
                return false;
            }
        };

        if (nSpheres > 1 && (kBend == 0 || eFENE > 0)) {
            IPotential2 pBonding;
            if (eFENE > 0 && eFENE < Double.POSITIVE_INFINITY) {
                pBonding = new P2Fene(2, eFENE);
            }
            else {
                // we need to do this to convince the system that the molecules are not rigid
                // if bondingInfo thinks molecules are rigid then intramolecular LJ will not be computed
                pBonding = new IPotential2() {
                    @Override
                    public double getRange() { return 2; }
                    @Override
                    public void u012add(double r2, double[] u012) { }
                };
            }
            List<int[]> pairs = new ArrayList<>();
            for (int i=0; i<nSpheres-1; i++) {
                pairs.add(new int[]{i,i+1});
            }
            bondingInfo.setBondingPotentialPair(species, pBonding, pairs);
        }
        List<int[]> triplets = new ArrayList<>();
        for (int i=0; i<nSpheres-2; i++) {
            triplets.add(new int[]{i,i+1,i+2});
        }
        if (kBend < Double.POSITIVE_INFINITY) {
            P3BondAngleStiffChain p3 = new P3BondAngleStiffChain(kBend);
            bondingInfo.setBondingPotentialTriplet(species, p3, triplets);
        }

        Simulation sim = new Simulation(Space3D.getInstance(), sm);
        if (params.seed != 0) {
            // fixed seed, for reproducible runs (e.g. to compare code versions step by step)
            sim.setRandom(new etomica.util.random.RandomMersenneTwister(params.seed));
            System.out.println("random seed set to " + params.seed);
        }
        sim.makeBox(new BoundaryRectangularNonperiodic(space));
        sim.box().setNMolecules(species, 1);

        PotentialMasterBonding.FullBondingInfo bondingInfodk = new PotentialMasterBonding.FullBondingInfo(sm);

        PotentialMasterBonding pmBondingdk = new PotentialMasterBonding(sm, sim.box(), bondingInfodk);
        P3BondAngleStiffChain p3dk = new P3BondAngleStiffChain(1);
        bondingInfodk.setBondingPotentialTriplet(species, p3dk, triplets);

        PotentialMasterBonding pmBonding = new PotentialMasterBonding(sm, sim.box(), bondingInfo);
        NeighborManager nbrManager = new NeighborManagerIntra(sim.box(), bondingInfo);
        if (ideal) {
            nbrManager = new NeighborManagerIntra(sim.box(), bondingInfo) {
                public NeighborIterator makeNeighborIterator() {
                    return new NeighborIterator() {
                        @Override
                        public void iterUpNeighbors(int i, NeighborConsumer consumer) {}

                        @Override
                        public void iterDownNeighbors(int i, NeighborConsumer consumer) {}

                        @Override
                        public void iterAllNeighbors(int i, NeighborConsumer consumer) {}

                        @Override
                        public double iterAndSumAllNeighbors(IAtom atom1, SuperNbrConsumer consumer) {return 0;}
                    };
                }

            };
        }
        PotentialComputePair pcPair;
        PotentialComputePairIncremental pcIncremental = null;
        if (params.incremental && !ideal) {
            // same energies, updated from the moved atoms instead of summing all pairs (see class)
            pcIncremental = new PotentialComputePairIncremental(sm, sim.box(), nbrManager, pTarget.getAtomPotentials(), bondingInfo);
            pcIncremental.debugCount = params.incrementalDebug;
            pcPair = pcIncremental;
        }
        else {
            pcPair = new PotentialComputePair(sm, sim.box(), nbrManager, pTarget.getAtomPotentials());
        }
        System.out.println("incremental energy: " + (pcIncremental != null) + ", ZENO grid search: " + params.zenoGrid);
        PotentialComputeAggregate pc = new PotentialComputeAggregate(pmBonding, pcPair);

        IntegratorMC integrator = new IntegratorMC(pc, sim.getRandom(), temperature, sim.box());

        System.out.println(steps+" steps");

        IntArrayList[] bonding = new IntArrayList[nSpheres];
        bonding[0] = new IntArrayList(new int[]{1});
        for (int i=1; i<nSpheres-1; i++) {
            bonding[i] = new IntArrayList(new int[]{i-1,i+1});
        }
        bonding[nSpheres-1] = new IntArrayList(new int[]{nSpheres-2});

        MCMoveClusterAngle angleMove1 = null;
        MCMoveClusterReptate reptateMove = null;
        MCMoveClusterShuffle shuffleMove = null;
        if (kBend < Double.POSITIVE_INFINITY) {
            angleMove1 = new MCMoveClusterAngle(pc, space, bonding, sim.getRandom(), 1);
            angleMove1.setBox(sim.box());
            integrator.getMoveManager().addMCMove(angleMove1);

            reptateMove = new MCMoveClusterReptate(pc, space, sim.getRandom());
            reptateMove.setBox(sim.box());
            integrator.getMoveManager().addMCMove(reptateMove);

            shuffleMove = new MCMoveClusterShuffle(pc, space, sim.getRandom());
            shuffleMove.setBox(sim.box());
            integrator.getMoveManager().addMCMove(shuffleMove);
            ((MCMoveStepTracker) shuffleMove.getTracker()).setAcceptanceTarget(0.3);
        }

        if (false) {
            ActivityIntegrate ai = new ActivityIntegrate(integrator);
            sim.getController().addActivity(ai, Long.MAX_VALUE, 10);

            double size = (nSpheres + 5) * 1.5;
            sim.box().getBoundary().setBoxSize(Vector.of(new double[]{size, size, size}));
            SimulationGraphic simGraphic = new SimulationGraphic(sim, SimulationGraphic.TABBED_PANE, "stuff", 1);
            DisplayBox displayBox0 = simGraphic.getDisplayBox(sim.box());
            displayBox0.setPixelUnit(new Pixel(300.0 / size));
            displayBox0.setShowBoundary(false);
            ((DisplayBoxCanvasG3DSys) displayBox0.canvas).setBackgroundColor(Color.WHITE);

            simGraphic.makeAndDisplayFrame();

            return;
        }

        long t1 = System.nanoTime();
        // if running interactively, don't use the file
        ActivityIntegrate ai = new ActivityIntegrate(integrator, steps/10);
        sim.getController().runActivityBlocking(ai);

        System.out.println("equilibration finished");
        if (angleMove1 != null) System.out.println("Angle move step size    " + angleMove1.getStepSize());
        if (shuffleMove != null) System.out.println("Shuffle move step size    "+shuffleMove.getStepSize());

        integrator.getMoveManager().setEquilibrating(false);

        double[] zenoSigma = new double[1];
        zenoSigma[type.getIndex()] = 1.0;                  // the only atom type, diameter 1

        // ---- optional: choose the number of ZENO walks automatically (MeterZENO2 only) ----
        // Same as VirialStarSingle.  MeterZENO2 estimates the bias that comes from using a finite
        // number of walks W per configuration (it compares the result from all W walks with the results
        // from each half).  The bias goes as 1/W.  A short trial run at W0 = zenoWalks measures the bias
        // b0 and the error; the main run then uses W = W0 * |b0| / (zenoBiasTol * expected final error),
        // so that the bias is at most zenoBiasTol times the final error bar (for both Rh and eta).
        if (params.zenoAutoWalks) {
            params.zeno2 = true;
            long w0 = params.zenoWalks + (params.zenoWalks % 2);
            long pilotSteps = params.zenoPilotSteps > 0 ? params.zenoPilotSteps : steps / 10;
            long nPilot = pilotSteps / params.zenoInterval;
            long nMain = steps / params.zenoInterval;
            if (nPilot < 10) throw new IllegalArgumentException("zeno trial run too short: only " + nPilot
                    + " ZENO samples; increase zenoPilotSteps or decrease zenoInterval");
            MeterZENO2 pilotZeno = new MeterZENO2(sim.box(), sim.getRandom(), zenoSigma, WalkerExterior.Shape.SPHERE);
            pilotZeno.setNumWalks(w0);
            pilotZeno.walker.setUseGrid(params.zenoGrid);
            AccumulatorAverageFixed accPilot = new AccumulatorAverageFixed(Math.max(1, nPilot / 20));
            DataPumpListener pumpPilot = new DataPumpListener(pilotZeno, accPilot, params.zenoInterval);
            integrator.getEventManager().addListener(pumpPilot);
            System.out.println("ZENO auto walks: trial run of " + pilotSteps + " steps (" + nPilot + " samples) with " + w0 + " walks");
            sim.getController().runActivityBlocking(new ActivityIntegrate(integrator, pilotSteps));
            integrator.getEventManager().removeListener(pumpPilot);

            double[] pilotBias = pilotZeno.getBias();
            double wNeeded = 0;
            int[] iCheck = {0, 6};                 // Rh, eta (practical viscosity, per bead)
            String[] nameCheck = {"Rh", "eta"};
            for (int k = 0; k < 2; k++) {
                int idx = iCheck[k];
                double errPilot = accPilot.getData(accPilot.ERROR).getValue(idx);
                double errMain = errPilot * Math.sqrt((double) nPilot / nMain);   // expected final error bar
                double b0 = Math.abs(pilotBias[idx]);
                double w = (Double.isNaN(errMain) || errMain == 0) ? Double.NaN : w0 * b0 / (params.zenoBiasTol * errMain);
                System.out.println("  " + nameCheck[k] + ": avg " + accPilot.getData(accPilot.AVERAGE).getValue(idx)
                        + "  bias at " + w0 + " walks " + pilotBias[idx] + "  expected final err " + errMain
                        + "  => walks needed " + (long) Math.ceil(w));
                if (!Double.isNaN(w)) wNeeded = Math.max(wNeeded, w);
            }
            long wNew = (long) Math.ceil(wNeeded);
            if (wNeeded == 0) {
                System.out.println("  could not estimate the walks needed (no error estimate); keeping " + w0);
                wNew = w0;
            }
            wNew = Math.max(params.zenoWalksMin, Math.min(params.zenoWalksMax, wNew));
            wNew += wNew % 2;                      // MeterZENO2 needs an even number of walks
            System.out.println("ZENO auto walks: using " + wNew + " walks (allowed range " + params.zenoWalksMin + " - " + params.zenoWalksMax + ")");
            params.zenoWalks = wNew;
        }

        DataSourceThetaSingle dsTheta = new DataSourceThetaSingle(sim.box(), temperature, kBend, pcPair, pmBondingdk);
        AccumulatorAverageFixed accTheta = new AccumulatorAverageFixed(steps/1000);
        DataPumpListener pumpTheta = new DataPumpListener(dsTheta, accTheta, 10);
        integrator.getEventManager().addListener(pumpTheta);

        MeterRadiusGyration meterRg = new MeterRadiusGyration(sim.box());

        AccumulatorAverageFixed accRg = new AccumulatorAverageFixed(steps/1000);
        DataPumpListener pumpRg = new DataPumpListener(meterRg, accRg, 10);
        integrator.getEventManager().addListener(pumpRg);
        // ---- ZENO: Rh, intrinsic viscosity, charge distribution ----
        // MeterZENO (original, random +/- charges) or, with -zeno2, MeterZENO2 (simplified, no random
        // charges, with a bias estimate).  The two put their outputs in different orders, so the
        // indices of Rh and eta are chosen here (same as VirialStarSingle).
        long zenoWalks = params.zenoWalks;
        if (params.zeno2 && zenoWalks % 2 != 0) zenoWalks++;   // MeterZENO2 needs an even number of walks
        MeterZENO meterZeno1 = null;
        MeterZENO2 meterZeno2 = null;
        IDataSource meterZeno;
        int iZenoRh, iZenoEta;   // eta = practical viscosity (per bead)
        if (params.zeno2) {
            meterZeno2 = new MeterZENO2(sim.box(), sim.getRandom(), zenoSigma, WalkerExterior.Shape.SPHERE);
            meterZeno2.setNumWalks(zenoWalks);   // must be even
            meterZeno2.walker.setUseGrid(params.zenoGrid);
            meterZeno2.setChargeBinWidth(params.chargeBinWidth);
            meterZeno = meterZeno2;
            iZenoRh = 0;
            iZenoEta = 6;
        }
        else {
            meterZeno1 = new MeterZENO(sim.box(), sim.getRandom(), zenoSigma, false, WalkerExterior.Shape.SPHERE);
            meterZeno1.setEigenvaluesForPade(true);
            meterZeno1.setNumWalks(zenoWalks);
            meterZeno1.walker.setUseGrid(params.zenoGrid);
            meterZeno1.setChargeBinWidth(params.chargeBinWidth);
            meterZeno = meterZeno1;
            iZenoRh = 0;
            iZenoEta = 5;
        }
        System.out.println("ZENO: " + (params.zeno2 ? "MeterZENO2" : "MeterZENO") + ", " + zenoWalks + " walks every " + params.zenoInterval + " steps");
        AccumulatorAverageFixed accZeno = new AccumulatorAverageFixed(10);
        DataPumpListener pumpZeno = new DataPumpListener(meterZeno, accZeno, params.zenoInterval);
        integrator.getEventManager().addListener(pumpZeno);


        ai = new ActivityIntegrate(integrator, steps);
        sim.getController().runActivityBlocking(ai);

        System.out.println();
        if (kBend < Double.POSITIVE_INFINITY) {
            System.out.println("Reptate move acceptance " + reptateMove.getTracker().acceptanceProbability());
            System.out.println("Angle move acceptance " + angleMove1.getTracker().acceptanceProbability());
            System.out.println("Shuffle move acceptance " + shuffleMove.getTracker().acceptanceProbability());
            System.out.println();
        }

        DataGroup allYourBase = (DataGroup)accTheta.getData();
        IData avg = allYourBase.getData(accTheta.AVERAGE.index);
        IData err = allYourBase.getData(accTheta.ERROR.index);
        IData cor = allYourBase.getData(accTheta.BLOCK_CORRELATION.index);

        System.out.println("dlnqdb: "+avg.getValue(0)+"   err: "+err.getValue(0)+"   cor: "+cor.getValue(0));
        System.out.println("dlnqdk: "+avg.getValue(1)+"   err: "+err.getValue(1)+"   cor: "+cor.getValue(1));
        System.out.println("qkboq: "+avg.getValue(2)+"   err: "+err.getValue(2)+"   cor: "+cor.getValue(2));
        System.out.println("qbboq: "+avg.getValue(3)+"   err: "+err.getValue(3)+"   cor: "+cor.getValue(3));

        double avgRg = accRg.getData(accRg.AVERAGE).getValue(0);
        double errRg = accRg.getData(accRg.ERROR).getValue(0);
        double corRg = accRg.getData(accRg.BLOCK_CORRELATION).getValue(0);

        System.out.println("Rg2: "+avgRg+"   err: "+errRg+"  cor: "+corRg);


        // ---- ZENO results ----
        IData zenoAvg = accZeno.getData(accZeno.AVERAGE);
        IData zenoErr = accZeno.getData(accZeno.ERROR);
        IData zenoCor = accZeno.getData(accZeno.BLOCK_CORRELATION);
        // Rh and eta (practical viscosity, per bead); the indices depend on the meter (see above)
        double avgRh = zenoAvg.getValue(iZenoRh), errRh = zenoErr.getValue(iZenoRh), corRh = zenoCor.getValue(iZenoRh);
        double avgEta = zenoAvg.getValue(iZenoEta), errEta = zenoErr.getValue(iZenoEta), corEta = zenoCor.getValue(iZenoEta);
        System.out.println("Rh: " + avgRh + "   err: " + errRh + "   cor: " + corRh);
        System.out.println("eta: " + avgEta + "   err: " + errEta + "   cor: " + corEta);
        double zenoBiasRh = Double.NaN, zenoBiasEta = Double.NaN;
        if (meterZeno2 != null) {
            // bias from using a finite number of walks per configuration: compare with err
            double[] bias = meterZeno2.getBias();
            zenoBiasRh = bias[iZenoRh];
            zenoBiasEta = bias[iZenoEta];
            System.out.println("ZENO2 bias (finite walks): Rh " + zenoBiasRh + "   eta " + zenoBiasEta);
            System.out.println("ZENO2 |bias|/err: Rh " + Math.abs(zenoBiasRh) / errRh + "   eta " + Math.abs(zenoBiasEta) / errEta
                    + "   (small, e.g. < 0.2, means " + zenoWalks + " walks is enough)");
        }

        // results_chain.csv: one row per run
        String outFile = System.getProperty("user.dir") + "/results_chain.csv";
        String header = "nSpheres,temperature,ideal,rc,Rg2,Rg2_err,Rg2_cor,Rh,Rh_err,Rh_cor,eta,eta_err,eta_cor,numSteps,"
                + "zenoMeter,zenoWalks,zenoInterval,zenoBias_Rh,zenoBias_eta";
        java.io.File outFileObj = new java.io.File(outFile);
        boolean outExists = outFileObj.exists();
        if (outExists) {
            // an old results_chain.csv (with different columns) is renamed, not overwritten or mixed with the new rows
            String oldHeader = "";
            try (java.io.BufferedReader br = new java.io.BufferedReader(new java.io.FileReader(outFileObj))) {
                String line = br.readLine();
                if (line != null) oldHeader = line.trim();
            } catch (Exception e) {}
            if (!oldHeader.equals(header)) {
                java.io.File renamed = new java.io.File(System.getProperty("user.dir") + "/results_chain_old_" + System.currentTimeMillis() + ".csv");
                if (outFileObj.renameTo(renamed)) {
                    System.out.println("results_chain.csv had the old columns; moved it to " + renamed.getName());
                    outExists = false;
                }
            }
        }
        try (FileWriter fw = new FileWriter(outFile, true)) {
            if (!outExists) fw.write(header + "\n");
            fw.write(String.format("%d,%.4f,%b,%.3f,%.8f,%.8f,%.6f,%.8f,%.8f,%.6f,%.8f,%.8f,%.6f,%d,%s,%d,%d,%.3e,%.3e%n",
                    nSpheres, temperature, ideal, rc, avgRg, errRg, corRg,
                    avgRh, errRh, corRh, avgEta, errEta, corEta,
                    steps, meterZeno2 != null ? "ZENO2" : "ZENO", zenoWalks, params.zenoInterval,
                    zenoBiasRh, zenoBiasEta));
        } catch (Exception e) { System.err.println("Could not write results_chain.csv: " + e.getMessage()); }

        // charge.csv: P(r), same format as the star code
        double[] bins = meterZeno2 != null ? meterZeno2.getChargeBins() : meterZeno1.getChargeBins();
        long nConf = meterZeno2 != null ? meterZeno2.getChargeConfs() : meterZeno1.getChargeConfs();
        double dr = params.chargeBinWidth;
        String chargeFile = System.getProperty("user.dir") + "/charge.csv";
        boolean chargeExists = new java.io.File(chargeFile).exists();
        try (FileWriter fw = new FileWriter(chargeFile, true)) {
            if (!chargeExists) fw.write("nSpheres,temperature,ideal,Rh,binWidth,nConf,r,r_over_Rh,C3P\n");
            for (int k = 0; k < bins.length; k++) {
                double r = (k + 0.5) * dr;
                double rho = (bins[k] / nConf) / (4 * Math.PI * r * r * dr);
                fw.write(String.format("%d,%.4f,%b,%.8f,%.4f,%d,%.6f,%.8f,%.8f%n",
                        nSpheres, temperature, ideal, avgRh, dr, nConf, r, r / avgRh, avgRh * avgRh * rho));
            }
        } catch (Exception e) { System.err.println("Could not write charge.csv: " + e.getMessage()); }

        long t2 = System.nanoTime();

        if (pcIncremental != null) {
            System.out.println("incremental energy: " + pcIncremental.numIncremental + " updates (avg " +
                    (pcIncremental.numIncremental > 0 ? pcIncremental.sumMoved / (double) pcIncremental.numIncremental : 0) +
                    " moved atoms), " + pcIncremental.numUnchanged + " unchanged, " + pcIncremental.numFull + " full sums");
        }
        System.out.println("time: "+(t2-t1)/1e9);
    }

    public enum TruncationChoice {
        SIMPLE, SHIFT, FORCESHIFT
    }

    /**
     * Inner class for parameters
     */
    public static class VirialChainParams extends ParameterBase {
        public int nSpheres = 3;
        public double temperature = 1;
        public long numSteps = 1000000;
        public double eFENE = 0;
        public double rc = 0;
        public double bondLength = 1;
        public TruncationChoice truncation = TruncationChoice.SHIFT;
        public double kBend = 0;
        public boolean ideal = false;
        public long zenoWalks = 2000;          // walks per ZENO call
        public int zenoInterval = 1000;        // MC steps between ZENO calls
        public double chargeBinWidth = 0.1;    // bin width for P(r); 0 = off
        /** use MeterZENO2 (simplified formulation, with bias estimate; zenoWalks must be even) instead of MeterZENO */
        public boolean zeno2 = false;
        /** choose the number of ZENO walks from a short trial run (turns on zeno2); zenoWalks is the starting guess */
        public boolean zenoAutoWalks = true;
        /** auto walks: the bias may be at most this fraction of the final error bar */
        public double zenoBiasTol = 0.1;
        /** auto walks: length of the trial run in MC steps (-1 = numSteps/10) */
        public long zenoPilotSteps = -1;
        /** auto walks: smallest and largest number of walks allowed */
        public long zenoWalksMin = 1000;
        public long zenoWalksMax = 1000000;
        /** compute energies incrementally from the moved atoms (PotentialComputePairIncremental) */
        public boolean incremental = true;
        /** check this many incremental energies against a full sum (throws on mismatch) */
        public long incrementalDebug = 0;
        /** use a grid for the ZENO nearest-atom search (same results, faster for large chains) */
        public boolean zenoGrid = true;
        /** random seed (0 = random seeds); only for testing, never reuse one seed for production runs */
        public int seed = 0;
    }
}
