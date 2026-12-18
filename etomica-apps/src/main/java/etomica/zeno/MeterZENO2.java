/* This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at http://mozilla.org/MPL/2.0/. */
package etomica.zeno;

import Jama.EigenvalueDecomposition;
import Jama.Matrix;
import etomica.atom.IAtom;
import etomica.box.Box;
import etomica.data.DataTag;
import etomica.data.IData;
import etomica.data.IDataInfo;
import etomica.data.IDataSource;
import etomica.data.types.DataDoubleArray;
import etomica.space.Tensor;
import etomica.space.Vector;
import etomica.space3d.Tensor3D;
import etomica.space3d.Vector3D;
import etomica.units.dimensions.Null;
import etomica.util.random.IRandom;

import java.util.Arrays;

/**
 * Computes various quantities that ZENO computes.
 * Follows a simplified formulation.
 */
public class MeterZENO2 implements IDataSource {
    protected final Box box;
    public WalkerExterior walker;
    protected long numWalks;
    protected IRandom random;
    protected Vector sSum;
    protected Vector eSum;
    protected Tensor seSum;
    double[] sigmaByType;
    // --- charge distribution P(r) (Mansfield & Douglas 2002) ---
    // Each hit adds charge R/numWalks to the bin at its distance from the COM,
    // so each conformation contributes its own Rh, and the total over all bins
    // (divided by chargeConfs) equals the average Rh.
    protected double chargeBinWidth = 0;          // 0 = off
    protected double[] chargeBins = new double[0];
    protected long chargeConfs = 0;
    protected double[] massByType = null;         // null = all atoms weighted equally
    protected final Vector com = new Vector3D();

    protected final DataDoubleArray data;
    protected final DataDoubleArray.DataInfoDoubleArray dataInfo;
    protected final DataTag tag;
    protected WalkerExterior.Shape shape;
    protected long numSteps;
    protected double[] biasSum;
    protected boolean fixedBoundingSphere = false;

    public MeterZENO2(Box box, IRandom random, double[] sigmaByType, WalkerExterior.Shape shape) {
        this.box = box;
        this.random = random;
        BoundingSphereGenerator.BoundingSphere bs  = BoundingSphereGenerator.getBoundingSphere(box, sigmaByType, shape);
        Vector boundingSphereCenter = bs.center;
        double boundingSphereRadius = bs.radius;

        this.walker = new WalkerExterior(box, sigmaByType, random, boundingSphereRadius, boundingSphereCenter, shape);
        this.sSum = new Vector3D();
        this.eSum = new Vector3D();
        this.seSum = new Tensor3D();
        this.sigmaByType = sigmaByType;

        // hydrodynamic radius, intrinsic conductivity, practical conductivity, q_eta, intrinsic viscosity, practical viscosity, practical viscosity just W
        data = new DataDoubleArray(7);
        dataInfo = new DataDoubleArray.DataInfoDoubleArray("zeno", Null.DIMENSION, new int[]{7});
        tag = new DataTag();
        dataInfo.addTag(tag);

        this.shape = shape;
        biasSum = new double[7];
    }

    public void setBoundingSphere(Vector center, double radius) {
        if (radius == 0) {
            fixedBoundingSphere = false;
            return;
        }
        walker.setBoundingSphere(center, radius);
        fixedBoundingSphere = true;
    }

    public void resetBoundingSphere() {
        BoundingSphereGenerator.BoundingSphere bs  = BoundingSphereGenerator.getBoundingSphere(box, sigmaByType, shape);
        walker.setBoundingSphere(bs.center, bs.radius);
    }

    public void setChargeBinWidth(double w) {
               chargeBinWidth = w;
           }

    /**
     * Weights used for the center of mass, indexed by atom type.
     * Should match the weights used for the radius of gyration.
     */
    public void setMassByType(double[] m) {
        massByType = m;
    }

    public double[] getChargeBins() {
               return chargeBins;
           }
    public long getChargeConfs() {
        return chargeConfs;
    }

    protected void computeCOM() {
        com.E(0);
        double totalMass = 0;
        for (IAtom a : box.getLeafList()) {
            double m = massByType == null ? 1 : massByType[a.getType().getIndex()];
            com.PEa1Tv1(m, a.getPosition());
            totalMass += m;
        }
        com.TE(1.0 / totalMass);
    }

    public void setNumWalks(long n) {
        if (n%2 != 0 || n <= 0) throw new IllegalArgumentException("number of walks must be a positive even number");
        this.numWalks = n;
    }

    protected void recordHit(Vector startPoint, Vector endPoint) {
        Vector boundingSphereCenter = walker.boundingSphereCenter;
        double boundingSphereRadius = walker.boundingSphereRadius;

        if (chargeBinWidth > 0) {
            double r = Math.sqrt(endPoint.Mv1Squared(com));
            int k = (int) (r / chargeBinWidth);
            if (k >= chargeBins.length) chargeBins = java.util.Arrays.copyOf(chargeBins, k + 1);
            chargeBins[k] += boundingSphereRadius / numWalks;
        }

        startPoint.ME(boundingSphereCenter);
        endPoint.ME(boundingSphereCenter);

        sSum.PE(startPoint);
        eSum.PE(endPoint);
        Tensor se = new Tensor3D();
        se.Ev1v2(startPoint, endPoint);
        seSum.PE(se);
    }

    protected double[] computeEverything(long hits, long walks, Vector s, Vector e, Tensor se) {
        double t = hits / (double)walks;
        double Rh = t * walker.boundingSphereRadius;
        Vector sAvg = new Vector3D();
        sAvg.Ea1Tv1(1.0/hits, s);
        Vector eAvg = new Vector3D();
        eAvg.Ea1Tv1(1.0/hits, e);
        Tensor seAvg = new Tensor3D();
        seAvg.PEa1Tt1(1.0/hits, se);

        Tensor polarizabilityTensor = this.computePolarizability(sAvg, eAvg, seAvg, t);
        double q_eta = this.computePadeApproximant(polarizabilityTensor);
        double meanPolarizability = polarizabilityTensor.trace() / 3.0;
        double intrinsicViscosityConventional = q_eta * meanPolarizability / this.box.getLeafList().size();
        // ZENO volume computed from interior walker
        double volume = computeVolume();
        double intrinsicConductivity = meanPolarizability / volume;
        double practicalConductivity = meanPolarizability / this.box.getLeafList().size();
        // std product uncertainty
        double intrinsicViscosity = q_eta * intrinsicConductivity;
        return new double[]{Rh, meanPolarizability, intrinsicConductivity, practicalConductivity, q_eta, intrinsicViscosity, intrinsicViscosityConventional};
    }

    public IData getData() {
        if (!fixedBoundingSphere) {
            resetBoundingSphere();
        }
        else if (walker.getUseGrid()) {
            walker.invalidateGrid();
        }
        if (chargeBinWidth > 0) {
            computeCOM();
            chargeConfs++;
        }
        long hits = 0;
        sSum.E(0);
        eSum.E(0);
        seSum.E(0);
        long hits1 = 0;
        Vector sSum2 = new Vector3D();
        Vector eSum2 = new Vector3D();
        Tensor seSum2 = new Tensor3D();
        double[] everything1 = null, everything2 = null;
        for(long walkNum = 0L; walkNum < this.numWalks; ++walkNum) {
            WalkerExterior.WalkResult result = this.walker.walk();
            if (result.hitObject) {
                hits++;
                this.recordHit(result.startPoint, result.endPoint);
            }
            if (2 * (walkNum+1) == numWalks) {
                sSum2.E(sSum);
                eSum2.E(eSum);
                seSum2.E(seSum);
                hits1 = hits;
                everything1 = computeEverything(hits, walkNum + 1, sSum2, eSum2, seSum2);
            }
        }
        sSum2.ME(sSum);
        eSum2.ME(eSum);
        seSum2.ME(seSum);
        sSum2.TE(-1);
        eSum2.TE(-1);
        seSum2.TE(-1);
        everything2 = computeEverything(hits-hits1, numWalks/2, sSum2, eSum2, seSum2);
        double[] everything = computeEverything(hits, numWalks, sSum, eSum, seSum);
        data.E(everything);

        for (int i=0; i<everything.length; i++) {
            biasSum[i] += everything[i] - (everything1[i] + everything2[i]) / 2;
        }

        numSteps++;
        return data;
    }

    public void resetBias() {
        numSteps = 0;
        Arrays.fill(biasSum, 0);
    }

    public double[] getBias() {
        double[] biasAvg = new double[biasSum.length];
        for (int i=0; i<biasAvg.length; i++) {
            biasAvg[i] = biasSum[i] / numSteps;
        }
        return biasAvg;
    }

    // returns volume occupied by atoms
    public double computeVolume() {
        if (shape == WalkerExterior.Shape.CUBE) return box.getLeafList().size();
        double excludedVolume = 0;
        double nominalVolume = 0;
        for (IAtom a : box.getLeafList()) {
            double rad1 = 0.5*sigmaByType[a.getType().getIndex()];
            nominalVolume += rad1*rad1*rad1;
            for (int j = a.getLeafIndex()+1; j<box.getLeafList().size(); j++) {
                double r2 = a.getPosition().Mv1Squared(box.getLeafList().get(j).getPosition());
                double rad2 = 0.5*sigmaByType[box.getLeafList().get(j).getType().getIndex()];
                double sigma = rad1+rad2;
                double sigma2 = sigma*sigma;
                if (r2 > sigma2) continue;
                double d = Math.sqrt(r2);
                // Google says so
                // https://mathematica.stackexchange.com/questions/73282/how-i-calculate-the-volume-of-multiple-intersecting-spheres
                excludedVolume += Math.PI/(12*d) * Math.pow(sigma - d, 2) * (d*d + 2*d*sigma - 3*Math.pow(rad1-rad2, 2));
            }
        }
        nominalVolume *= 4.0/3.0 * Math.PI;
        return nominalVolume - excludedVolume;
    }

    public Tensor computePolarizability(Vector s, Vector e, Tensor se, double t) {
        Tensor polarizabilityTensor = new Tensor3D();
        polarizabilityTensor.Ev1v2(s, e);
        polarizabilityTensor.ME(se);
        polarizabilityTensor.TE(-12 * Math.PI * walker.boundingSphereRadius * t);

        Tensor pt = new Tensor3D();
        pt.E(polarizabilityTensor);
        pt.transpose();
        polarizabilityTensor.PE(pt);
        polarizabilityTensor.TE(0.5);
        return polarizabilityTensor;
    }

    public double computePadeApproximant(Tensor polarizabilityTensor) {
        Matrix m = new Matrix(polarizabilityTensor.toArray(), 3);
        EigenvalueDecomposition eigen = new EigenvalueDecomposition(m);
        double[] alphas = eigen.getRealEigenvalues();
        double alpha1 = alphas[0];
        double alpha2 = alphas[1];
        double alpha3 = alphas[2];

        double alpha2_alpha1 = alpha2 / alpha1;
        double alpha3_alpha2 = alpha3 / alpha2;
        if (alpha2_alpha1 < 0.0 || alpha3_alpha2 < 0.0) {
            System.err.println("*** Warning ***\n");
            System.err.println("Could not compute Prefactor for computing intrinsic viscosity, Viscometric radius, or Intrinsic viscosity.  This is likely due to Electric polarizability tensor standard deviations being too high.  Try increasing the number of walks?\n\n");
        }

        double x1 = Math.log(alpha2_alpha1);
        double x2 = Math.log(alpha3_alpha2);
        return this.computePadeApproximant(x1, x2);
    }

    public double computePadeApproximant(double x1, double x2) {
        double[] delta_i = new double[]{4.8, 0.66, -1.247, 0.787};
        double[] k_i = new double[]{0.0, 1.04, 2.012, 2.315};
        double[] b_i = new double[]{0.68, -7.399, 1.048, 0.136};
        double[] t_i = new double[]{0.0, 1.063, 0.895, 4.993};
        double[] B_i = new double[]{1.925, -8.611, 1.652, -0.12};
        double[] q_i = new double[]{0.0, 1.344, 2.029, 1.075};
        double[] c_i = new double[]{13.43, 16.17, 0.51, -5.86};
        double[] r_i = new double[]{0.0, 0.489, 0.879, 2.447};
        double[] A_i = new double[]{16.23, -15.92, 14.83, -3.74};
        double[] v_i = new double[]{0.0, 0.462, 1.989, 4.6};
        double[] m_i = new double[]{2.786, 0.293, -0.11, 0.012};
        double[] u_i = new double[]{0.0, 0.556, 2.034, 3.024};
        double delta = 0.0;
        double b = 0.0;
        double B = 0.0;
        double c = 0.0;
        double A = 0.0;
        double m = 0.0;

        for(int i = 0; i < 4; ++i) {
            delta += delta_i[i] * Math.exp(-k_i[i] * x1);
            b += b_i[i] * Math.exp(-t_i[i] * x1);
            B += B_i[i] * Math.exp(-q_i[i] * x1);
            c += c_i[i] * Math.exp(-r_i[i] * x1);
            A += A_i[i] * Math.exp(-v_i[i] * x1);
            m += m_i[i] * Math.exp(-u_i[i] * x1);
        }

        return (delta * A + c * x2 + b * Math.pow(x2, 2.0) + 4.0 * Math.pow(x2, m)) / (6.0 * A + 6.0 * c * x2 / delta + B * Math.pow(x2, 2.0) + 5.0 * Math.pow(x2, m));
    }

    @Override
    public IDataInfo getDataInfo() {
        return dataInfo;
    }

    double maxR;

    @Override
    public DataTag getTag() {
        return tag;
    }

}

