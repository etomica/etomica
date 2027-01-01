/* This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at http://mozilla.org/MPL/2.0/. */
package etomica.zeno;

import etomica.action.activity.ActivityIntegrate;
import etomica.atom.AtomType;
import etomica.atom.IAtomList;
import etomica.box.Box;
import etomica.config.IConformation;
import etomica.data.AccumulatorAverageFixed;
import etomica.data.DataPumpListener;
import etomica.data.IData;
import etomica.graphics.SimulationGraphic;
import etomica.integrator.IntegratorMC;
import etomica.potential.compute.PotentialComputeAggregate;
import etomica.simulation.Simulation;
import etomica.space3d.Space3D;
import etomica.species.ISpecies;
import etomica.species.SpeciesBuilder;
import etomica.util.ParameterBase;
import etomica.util.ParseArgs;

/**
 * Compute quantities that ZENO computes for an ideal chain.
 * See <a href="https://dx.doi.org/10.1103/PhysRevE.81.021803">Influence
 * of variable hydrodynamic interaction strength on the transport properties
 * of coiled polymers</a>
 */
public class ZenoIdealChain {
    // for N=10, fig says Rh=3.98(4), eta=2.05(10)

    public static void main(String[] args) {
        long t1 = System.nanoTime();
        ParametersZENOConfig params = new ParametersZENOConfig();

        if (args.length > 0) {
            ParseArgs.doParseArgs(params, args);
        }
        else {
            params.numAtoms = 1000;
            params.steps = 100;
            params.walks = 4000;
            params.pForward = 0.5;
            params.pBack = 0;
        }

        System.out.println("number of atoms: "+params.numAtoms);
        System.out.println("steps: "+params.steps);
        System.out.println("walks: "+params.walks);
        double pOrth = 1 - params.pForward - params.pBack;
        System.out.println("bond probabilities: "+params.pBack+" "+pOrth+" "+params.pForward);
        Simulation sim = new Simulation(Space3D.getInstance());
        AtomType type = AtomType.simpleFromSim(sim);
        ISpecies species = new SpeciesBuilder(sim.getSpace())
                .addCount(type, params.numAtoms)
                .withConformation(new IConformation() {
                    @Override
                    public void initializePositions(IAtomList atomList) {}
                })
                .build();
        sim.addSpecies(species);
        sim.addBox(new Box(sim.getSpace()));
        sim.box().setNMolecules(species, 1);
        IntegratorMC integrator = new IntegratorMC(new PotentialComputeAggregate(),sim.getRandom(),1,sim.box());
        MCMoveIdealChain moveIdealChain = new MCMoveIdealChain(sim.box(), sim.getRandom(), params.pBack, params.pForward);
        if (params.fixed) {
            moveIdealChain.doTrial();
            moveIdealChain.acceptNotify();
        }
        else {
            integrator.getMoveManager().addMCMove(moveIdealChain);
        }

        ActivityIntegrate ai = new ActivityIntegrate(integrator,params.steps);

        MeterZENO meterZENO = new MeterZENO(sim.box(), sim.getRandom(), new double[]{1}, false, WalkerExterior.Shape.CUBE);
        meterZENO.walker.setUseGrid(true);
        meterZENO.walker.setCellSizeFactor(params.numAtoms > 30000 ? 24 : 16);
        meterZENO.setEigenvaluesForPade(true);
        meterZENO.setNumWalks(params.walks);
        AccumulatorAverageFixed accZENO = new AccumulatorAverageFixed(1);
        DataPumpListener pumpZENO = new DataPumpListener(meterZENO, accZENO);
        if (params.oldZENO) integrator.getEventManager().addListener(pumpZENO);

        MeterZENO2 meterZENO2 = new MeterZENO2(sim.box(), sim.getRandom(), new double[]{1}, WalkerExterior.Shape.CUBE);
        meterZENO2.walker.setUseGrid(true);
        // larger cells are faster for long chains, where much of each walk is far from the atoms
        meterZENO2.walker.setCellSizeFactor(params.numAtoms > 30000 ? 24 : 16);
        meterZENO2.setNumWalks(params.walks);
        AccumulatorAverageFixed accZENO2 = new AccumulatorAverageFixed(1);
        DataPumpListener pumpZENO2 = new DataPumpListener(meterZENO2, accZENO2);
        integrator.getEventManager().addListener(pumpZENO2);

        if (params.fixed) {
            System.out.println("bounding sphere radius: "+meterZENO2.walker.boundingSphereRadius);
        }

        if (false) {
            ai =new ActivityIntegrate(integrator);
            sim.getController().addActivity(ai);
            SimulationGraphic simGraphic = new SimulationGraphic(sim, SimulationGraphic.TABBED_PANE, "ZENO");
            simGraphic.makeAndDisplayFrame();
            return;
        }
        sim.getController().runActivityBlocking(ai);

        if (params.oldZENO) {
            IData dataAvg = accZENO.getData(accZENO.AVERAGE);
            IData dataErr = accZENO.getData(accZENO.ERROR);
            System.out.println("\nK+- V+-");
            System.out.println("Hydrodynamic radius: " + dataAvg.getValue(0) + " " + dataErr.getValue(0));
            System.out.println("Practical conductivity: " + dataAvg.getValue(2) + " " + dataErr.getValue(2));
            System.out.println("Shape factor (q): " + dataAvg.getValue(3) + " " + dataErr.getValue(3));
            System.out.println("Practical viscosity: " + dataAvg.getValue(5) + " " + dataErr.getValue(5));
            System.out.println();
        }

        IData dataAvg = accZENO2.getData(accZENO2.AVERAGE);
        IData dataErr = accZENO2.getData(accZENO2.ERROR);
        double[] bias = meterZENO2.getBias();
        System.out.println("vectors");
        System.out.println("Hydrodynamic radius: " + dataAvg.getValue(0)+" "+dataErr.getValue(0)+" "+bias[0]);
        System.out.println("Practical conductivity: " + dataAvg.getValue(3)+" "+dataErr.getValue(3)+" "+bias[3]);
        System.out.println("Shape factor (q): " + dataAvg.getValue(4)+" "+dataErr.getValue(4)+" "+bias[4]);
        System.out.println("Practical viscosity: " + dataAvg.getValue(6)+" "+dataErr.getValue(6)+" "+bias[6]);
        long t2 = System.nanoTime();
        System.out.println("time: " + (double)(t2 - t1) / (double)1.0E9F);
    }

    public static class ParametersZENOConfig extends ParameterBase {
        public int numAtoms;
        public long steps = 1000;
        public long walks = 1000;
        public double pBack, pForward;
        public boolean oldZENO;
        public boolean fixed;
    }
}

