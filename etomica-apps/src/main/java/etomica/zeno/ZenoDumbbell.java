/* This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at http://mozilla.org/MPL/2.0/. */
package etomica.zeno;

import etomica.action.activity.ActivityIntegrate;
import etomica.atom.AtomType;
import etomica.atom.IAtom;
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
 * Compute quantities that ZENO computes for a rigid and fixed asymmetric
 * dumbbell.
 */
public class ZenoDumbbell {

    public static void main(String[] args) {
        long t1 = System.nanoTime();
        ParametersZENOConfig params = new ParametersZENOConfig();

        if (args.length > 0) {
            ParseArgs.doParseArgs(params, args);
        }
        else {
            params.numAtoms = 1;
            params.walks = 1000000;
            params.sigmaB = 0.5;
        }

        System.out.println("walks: "+params.walks);
        Simulation sim = new Simulation(Space3D.getInstance());
        AtomType type1 = AtomType.simpleFromSim(sim);
        AtomType type2 = AtomType.simpleFromSim(sim);
        ISpecies species = new SpeciesBuilder(sim.getSpace())
                .addCount(type1, 1)
                .addCount(type2, 1)
                .withConformation(new IConformation() {
                    @Override
                    public void initializePositions(IAtomList atomList) {
                        IAtom a0 = atomList.get(0);
                        a0.getPosition().E(0);
                        IAtom a1 = atomList.get(1);
                        a1.getPosition().E(0);
                        a1.getPosition().setX(0, 0.5 + 0.5+params.sigmaB);
                    }
                })
                .build();
        sim.addSpecies(species);
        sim.addBox(new Box(sim.getSpace()));
        sim.box().setNMolecules(species, 1);
        double[] sigma = new double[]{1,params.sigmaB};

        MeterZENO meterZENO = new MeterZENO(sim.box(), sim.getRandom(), sigma, false, WalkerExterior.Shape.SPHERE);
        WalkerExterior w = meterZENO.walker;
        System.out.println("bounding sphere at "+w.boundingSphereCenter+" radius "+w.boundingSphereRadius);
        meterZENO.setNumWalks(params.walks/100);

        MeterZENO2 meterZENO2 = new MeterZENO2(sim.box(), sim.getRandom(), sigma,  WalkerExterior.Shape.SPHERE);
        meterZENO2.setNumWalks(params.walks/100);

        IntegratorMC integrator = new IntegratorMC(new PotentialComputeAggregate(),sim.getRandom(),1,sim.box());

        AccumulatorAverageFixed accZENO1 = new AccumulatorAverageFixed(1);
        DataPumpListener pump1 = new DataPumpListener(meterZENO, accZENO1);
        integrator.getEventManager().addListener(pump1);

        AccumulatorAverageFixed accZENO2 = new AccumulatorAverageFixed(1);
        DataPumpListener pump2 = new DataPumpListener(meterZENO2, accZENO2);
        integrator.getEventManager().addListener(pump2);

        ActivityIntegrate ai = new ActivityIntegrate(integrator,100);
        if (false) {
            sim.getController().addActivity(ai);
            SimulationGraphic simGraphic = new SimulationGraphic(sim, SimulationGraphic.TABBED_PANE, "ZENO");
            simGraphic.makeAndDisplayFrame();
            return;
        }
        sim.getController().runActivityBlocking(ai);
        
        IData dataAvg = accZENO1.getData(accZENO1.AVERAGE);
        IData dataErr = accZENO1.getData(accZENO1.ERROR);
        System.out.println("K+- V+-");
        System.out.println("Hydrodynamic radius: " + dataAvg.getValue(0)+" "+dataErr.getValue(0));
        System.out.println("Practical conductivity: " + dataAvg.getValue(2)+" "+dataErr.getValue(2));
        System.out.println("Shape factor (q): " + dataAvg.getValue(3)+" "+dataErr.getValue(3));
        System.out.println("Practical viscosity: " + dataAvg.getValue(5)+" "+dataErr.getValue(5));
        System.out.println();

        dataAvg = accZENO2.getData(accZENO2.AVERAGE);
        dataErr = accZENO2.getData(accZENO2.ERROR);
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
        public long walks = 1000000;
        public double sigmaB = 1;
    }
}

