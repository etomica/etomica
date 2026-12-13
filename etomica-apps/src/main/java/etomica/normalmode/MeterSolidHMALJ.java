/* This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at http://mozilla.org/MPL/2.0/. */

package etomica.normalmode;

import etomica.atom.IAtom;
import etomica.box.Box;
import etomica.data.DataTag;
import etomica.data.IData;
import etomica.data.IDataInfo;
import etomica.data.IDataSourcePotential;
import etomica.data.types.DataDoubleArray;
import etomica.data.types.DataDoubleArray.DataInfoDoubleArray;
import etomica.potential.compute.PotentialCallback;
import etomica.potential.compute.PotentialCompute;
import etomica.space.Space;
import etomica.space.Tensor;
import etomica.space.Vector;
import etomica.units.dimensions.Null;

public class MeterSolidHMALJ implements IDataSourcePotential, PotentialCallback {
    protected Vector[] latticePositions;
    protected final int dim;
    protected final DataTag tag;
    protected DataInfoDoubleArray dataInfo;
    protected DataDoubleArray data;
    protected final PotentialCompute potentialMaster;
    protected double T;
    protected double latticeEnergy, latticePressure;
    protected final Box box;
    protected final CoordinateDefinition coordinateDefinition;
    protected final Space space;
    protected double uShift, pShift;
    protected double gV, gVV, mV, mVV;
    protected double fV , fVV, dP, dB;
    protected double mT, mVT;
    protected Vector dri, drj, drij;
    protected boolean callComputeAll = true;
    protected double virial, Fdr , rHr , drHdr, rHdr;
    protected int N;
    public MeterSolidHMALJ(Space space, PotentialCompute potentialCompute, CoordinateDefinition coordinateDefinition, double[] elasticParams, double T) {
        int nData = 10;
        this.coordinateDefinition = coordinateDefinition;
        tag = new DataTag();
        this.potentialMaster = potentialCompute;
        dim = space.D();
        this.space = space;
        this.T = T;
        box = coordinateDefinition.getBox();
        latticeEnergy = potentialCompute.computeAll(false);
        latticePressure = -potentialCompute.getLastVirial() / (box.getBoundary().volume() * dim);

        dataInfo = new DataInfoDoubleArray("Stuff", Null.DIMENSION, new int[]{nData});
        dataInfo.addTag(tag);
        data = new DataDoubleArray(nData);

        gV = elasticParams[0];
        gVV = elasticParams[1];

        N = box.getMoleculeList().size();
        double V = box.getBoundary().volume();
        double rho = N / V;
        fV = (dP/T-rho)/(3*(N-1));
        fVV = fV*fV - (dB/T-rho)/(3*V*(N-1)) + 2.0*fV/(3.0*V);

        mV = gV - 1.0 / 3.0;
        mVV = gVV + gV * gV + 2.0 / 9.0;
        mT = 1.0 / 2.0 / T;
        mVT = mT * (mV + 1.0 / 3.0);

        dri = space.makeVector();
        drj = space.makeVector();
        drij = space.makeVector();

        this.uShift = 0;
        this.pShift = 0;

        latticePositions = box.getSpace().makeVectorArray(N);
    }

    @Override
    public IDataInfo getDataInfo() {
        return dataInfo;
    }

    @Override
    public DataTag getTag() {
        return tag;
    }

    /**
     * Computes total pressure in box by summing virial over all pairs, and adding
     * ideal-gas contribution.
     */
    @Override
    public IData getData() {

        Vector rCOM = space.makeVector();
        for (IAtom atom : box.getLeafList()) {
            rCOM.PE(atom.getPosition());
        }
        rCOM.TE(1.0 / N);
        for (IAtom atom : box.getLeafList()) {
            int iAtom = atom.getLeafIndex();
            latticePositions[iAtom].Ev1Pv2(coordinateDefinition.getLatticePosition(atom), rCOM);
        }

        virial = 0 ;
        Fdr = 0;
        rHr = 0 ;
        drHdr = 0;
        rHdr = 0;

        double U;
        if (callComputeAll) {
            PotentialCallback callback = this;
            U = potentialMaster.computeAll(false, callback);
        } else {
            U = potentialMaster.getLastEnergy();
        }

        double virial2 = 1.0 / 9.0 * rHr - 2.0 / 9.0 * virial;
        double dFdeVdr = - 1.0 / 3.0 * rHdr;

        double[] x = data.getData();
        double V = box.getBoundary().volume();
        int N = box.getMoleculeList().size();
        double rho = N / V;
        double T2 = T * T;

        //U
        x[0] = U - uShift;
        x[1] = U + 3.0 / 2.0 * (N - 1.0) * T + 1.0 / 2.0 * Fdr - uShift;

        //P
        x[2] = rho * T - virial / (3 * V) - pShift;
        x[3] = 3.0 * (N - 1.0) / V * T * gV - virial / (3 * V) + mV * Fdr / V + T / V - pShift;

        //Cv
        x[4] = x[0] * x[0] / T2;
        x[5] = 3.0 / 2.0 * (N - 1.0) - 1.0 / 4.0 / T * (Fdr + drHdr) + x[1] * x[1] /  T2;

        //B
        x[6] = rho * T + virial2 / V - x[2] * x[2] * V / T;
        x[7] = - 3.0 * (N - 1) / V * T * gVV + (virial2 + mV * mV * drHdr - mVV * Fdr - 2.0 * mV * dFdeVdr) / V + T / V - x[3] * x[3] * V / T;

        //G
        x[8] = rho + x[0] * x[2] / T2;
        x[9] = 3.0 * (N - 1) * gV / V + (gV * Fdr - mV * drHdr + dFdeVdr) / 2.0 / V / T + T / V + x[1] * x[3] / T2;

        return data;
    }

    @Override
    public void pairCompute(int i, int j, Vector rij, double[] u012) {
        double du = u012[1]; // r u'
        double d2u = u012[2];// r2 u''
        double rij2 = rij.squared();
        IAtom iAtom = box.getLeafList().get(i);
        IAtom jAtom = box.getLeafList().get(j);
        dri.Ev1Mv2(iAtom.getPosition(), latticePositions[i]);
        box.getBoundary().nearestImage(dri);
        drj.Ev1Mv2(jAtom.getPosition(), latticePositions[j]);
        box.getBoundary().nearestImage(drj);
        drij.Ev1Mv2(drj, dri); // drij = rj - ri  (NOT ri - rj)!!!

        // Fr
        virial += -du;
        // Fdr
        Fdr += -du / rij2 * rij.dot(drij);

        // Hij
        Tensor Hij = space.makeTensor();
        Hij.Ev1v2(rij, rij);
        Hij.TE((d2u - du) / rij2 / rij2);
        Hij.PE(0,0, du / rij2);
        Hij.PE(1,1, du / rij2);
        Hij.PE(2,2, du / rij2);

        Vector tmpV = space.makeVector();

        // rHr
        tmpV.E(rij);
        Hij.transform(tmpV);
        rHr += rij.dot(tmpV);

        // drHdr
        tmpV.E(drij);
        Hij.transform(tmpV); // tmpV = Hij.drj
        drHdr += drij.dot(tmpV);

        // rHdr
        tmpV.E(drij);
        Hij.transform(tmpV); // tmpV = Hij.drj
        rHdr += rij.dot(tmpV);

    }

    public void setShift(double uShift, double pShift) {
        this.uShift = uShift;
        this.pShift = pShift;
    }

    @Override
    public boolean needsForces() {
        return true;
    }

    @Override
    public PotentialCallback getPotentialCallback() {
        return this;
    }

    @Override
    public void doCallComputeAll(boolean callComputeAll) {
        this.callComputeAll = callComputeAll;
    }

    public boolean wantsHessian() {
        return true;
    }

    public boolean needsPairCallback() {
//        return doD2;
        return true;
    }

}