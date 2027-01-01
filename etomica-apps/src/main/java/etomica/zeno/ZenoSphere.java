/* This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at http://mozilla.org/MPL/2.0/. */
package etomica.zeno;

import etomica.action.activity.ActivityIntegrate;
import etomica.atom.AtomType;
import etomica.box.Box;
import etomica.data.AccumulatorAverageFixed;
import etomica.data.DataPumpListener;
import etomica.data.IData;
import etomica.integrator.IntegratorEvent;
import etomica.integrator.IntegratorListener;
import etomica.integrator.IntegratorListenerAction;
import etomica.integrator.IntegratorMC;
import etomica.potential.compute.PotentialComputeAggregate;
import etomica.simulation.Simulation;
import etomica.space3d.Space3D;
import etomica.space3d.Vector3D;
import etomica.species.ISpecies;
import etomica.species.SpeciesBuilder;
import etomica.util.ParameterBase;
import etomica.util.ParseArgs;

/**
 * Compute quantities that ZENO computes for a single sphere,
 */
public class ZenoSphere {

    public static void main(String[] args) {
        long t1 = System.nanoTime();
        ParametersZENOConfig params = new ParametersZENOConfig();

        if (args.length > 0) {
            ParseArgs.doParseArgs(params, args);
        }
        else {
        }

        System.out.println("walks: "+params.walks);
        Simulation sim = new Simulation(Space3D.getInstance());
        AtomType type1 = AtomType.simpleFromSim(sim);
        ISpecies species = new SpeciesBuilder(sim.getSpace())
                .addAtom(type1, new Vector3D())
                .build();
        sim.addSpecies(species);
        sim.addBox(new Box(sim.getSpace()));
        sim.box().setNMolecules(species, 1);
        double[] sigma = new double[]{1};

        double R = params.R;
        int numX = params.numX;
        long numSteps = params.numSteps;
        if (numX != 1 && numSteps != 1) {
            throw new RuntimeException("Either numX or numSteps should be 1");
        }

        MeterZENO meterZENO = new MeterZENO(sim.box(), sim.getRandom(), sigma, false, WalkerExterior.Shape.SPHERE);
        meterZENO.setBoundingSphere(new Vector3D(), R);
        meterZENO.setNumWalks(params.walks);

        MeterZENO meterZENO21 = new MeterZENO(sim.box(), sim.getRandom(), sigma, true, WalkerExterior.Shape.SPHERE);
        meterZENO21.setBoundingSphere(new Vector3D(), R);
        meterZENO21.setNumWalks(params.walks);
        meterZENO21.printEachUVW = true;

        MeterZENO2 meterZENO2 = new MeterZENO2(sim.box(), sim.getRandom(), sigma,  WalkerExterior.Shape.SPHERE);
        meterZENO2.setNumWalks(params.walks);
        meterZENO2.setBoundingSphere(new Vector3D(), R);

        IntegratorMC integrator = new IntegratorMC(new PotentialComputeAggregate(),sim.getRandom(),1,sim.box());

        AccumulatorAverageFixed accZENO1 = new AccumulatorAverageFixed(1);
        DataPumpListener pump1 = new DataPumpListener(meterZENO, accZENO1);
        integrator.getEventManager().addListener(pump1);

        if (params.numX > 1) {
            integrator.getEventManager().addListener(new IntegratorListenerAction(meterZENO21));
        }

        AccumulatorAverageFixed accZENO2 = new AccumulatorAverageFixed(1);
        DataPumpListener pump2 = new DataPumpListener(meterZENO2, accZENO2);
        integrator.getEventManager().addListener(pump2);

        if (numX > 1) {
            final double dx = (2 * R - 1) / (numX - 1);
            integrator.getEventManager().addListener(new IntegratorListener() {

                @Override
                public void integratorStepStarted(IntegratorEvent e) {
                    long step = integrator.getStepCount();
                    // the first trial has step=1
                    double x = -R + 0.5 + dx * (step - 1);
                    meterZENO.setBoundingSphere(new Vector3D(x, 0, 0), R);
                    meterZENO2.setBoundingSphere(new Vector3D(x, 0, 0), R);
                    meterZENO21.setBoundingSphere(new Vector3D(x, 0, 0), R);
                }
            });
        }

        ActivityIntegrate ai = new ActivityIntegrate(integrator,numX*numSteps);
        sim.getController().runActivityBlocking(ai);
        
        IData dataAvg = accZENO1.getData(accZENO1.AVERAGE);
        IData dataErr = accZENO1.getData(accZENO1.ERROR);
        System.out.println("\nK+- V+-");
        System.out.println("Hydrodynamic radius: " + dataAvg.getValue(0)+" "+dataErr.getValue(0));
        System.out.println("Practical conductivity: " + dataAvg.getValue(2)+" "+dataErr.getValue(2));
        System.out.println("Shape factor (q): " + dataAvg.getValue(3)+" "+dataErr.getValue(3));
        System.out.println("Practical viscosity: " + dataAvg.getValue(5)+" "+dataErr.getValue(5));
        System.out.println();
        double err1cond = dataErr.getValue(2);
        double err1eta = dataErr.getValue(5);

        if (numX > 1) {
            double eq21eta = meterZENO21.getIntrinsicViscosityEq21();
            double eq21sigma = meterZENO21.getIntrinsicConductivityEq21();
            double eq21Rh = meterZENO21.getHydrodynamicRadiusEq21();
            System.out.println("Mansfield 2008 Eq 21");
            System.out.println("Hydrodynamic radius: " + eq21Rh);
            System.out.println("Practical conductivity: " + eq21sigma);
            System.out.println("Practical viscosity: " + eq21eta);
            System.out.println();
        }

        dataAvg = accZENO2.getData(accZENO2.AVERAGE);
        dataErr = accZENO2.getData(accZENO2.ERROR);
        double[] bias = meterZENO2.getBias();
        System.out.println("vectors");
        System.out.println("Hydrodynamic radius: " + dataAvg.getValue(0)+" "+dataErr.getValue(0)+" "+bias[0]);
        System.out.println("Practical conductivity: " + dataAvg.getValue(3)+" "+dataErr.getValue(3)+" "+bias[3]);
        System.out.println("Shape factor (q): " + dataAvg.getValue(4)+" "+dataErr.getValue(4)+" "+bias[4]);
        System.out.println("Practical viscosity: " + dataAvg.getValue(6)+" "+dataErr.getValue(6)+" "+bias[6]);
        double err2cond = dataErr.getValue(3);
        double err2eta = dataErr.getValue(6);

        if (numSteps > 1) {
            System.out.println("\nerror ratio: "+(err2cond/err1cond)+" "+(err2eta/err1eta));
        }

        long t2 = System.nanoTime();
        System.out.println("time: " + (double)(t2 - t1) / (double)1.0E9F);
    }

    public static class ParametersZENOConfig extends ParameterBase {
        public long walks = 1000000;
        // bounding sphere radius
        public double R = 1.5;
        // number of x coordinates for bounding sphere radius
        public int numX = 11;
        // number of integrator steps (when numX=1, otherwise numSteps should be 1)
        public long numSteps = 1;
    }
}

