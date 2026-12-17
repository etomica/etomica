/* This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at http://mozilla.org/MPL/2.0/. */

package etomica.normalmode;

import etomica.atom.IAtom;
import etomica.atom.IAtomList;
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

public class MeterSolidHMAEAM implements IDataSourcePotential, PotentialCallback {
    protected final DataTag tag;
    protected DataInfoDoubleArray dataInfo;
    protected DataDoubleArray data;
    protected final PotentialCompute potentialMaster;
    protected double latticeEnergy, latticePressure;
    protected final Box box;
    protected double pRes, bpHarm;
    protected final CoordinateDefinition coordinateDefinition;
    protected double drHdr;
    protected final Space space;
    protected double uShift, pShift;
    protected double virial2;
    protected double gV, gVV, mV, mVV;
    protected double mT, mVT;
    protected Vector dri, drj, drij;
    protected boolean callComputeAll = true;
    protected Vector[] latticePositions;
    protected double V, rho, T;
    protected int N;

    public MeterSolidHMAEAM(Space space, PotentialCompute potentialCompute, CoordinateDefinition coordinateDefinition, double[] elasticParams, double T) {
        int nData = 10;
        this.coordinateDefinition = coordinateDefinition;
        tag = new DataTag();
        this.potentialMaster = potentialCompute;
        this.space = space;
        this.T = T;

        box = coordinateDefinition.getBox();
        N = box.getMoleculeList().size();
        V = box.getBoundary().volume();
        rho = N / V;

        latticeEnergy = potentialCompute.computeAll(false);
        latticePressure = -potentialCompute.getLastVirial() / (3 * V);

        dataInfo = new DataInfoDoubleArray("Stuff", Null.DIMENSION, new int[]{nData});
        dataInfo.addTag(tag);
        data = new DataDoubleArray(nData);

        gV = elasticParams[0];
        gVV = elasticParams[1];

        mV = gV - 1.0 / 3.0;
        mVV = gVV + gV * gV + 2.0 / 9.0;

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
    public DataTag getTag() { return tag;}

    public void setTemperature(double T) { this.T = T;}

    public double getTemperature() { return this.T;}

    public void setPRes(double pRes) {
        this.pRes = pRes;
        bpHarm = pRes / T;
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
            int i = atom.getLeafIndex();
            latticePositions[i].Ev1Pv2(coordinateDefinition.getLatticePosition(atom), rCOM);
        }

        double Fdr = 0;
        virial2 = 0 ;
        drHdr = 0;

        double U;
        if (callComputeAll) {
            U = potentialMaster.computeAll(true, this);
        } else {
            U = potentialMaster.getLastEnergy();
        }

        double[] x = data.getData();
        double virial = potentialMaster.getLastVirial();
        double virial2 = potentialMaster.getLastVirial2();
        Vector[] forces = potentialMaster.getForces();
        Vector[] dFdeV = potentialMaster.getdFdeV();

        double dFdeVdr = 0;

        IAtomList atoms = box.getLeafList();
        for (IAtom a : atoms) {
            Vector F = forces[a.getLeafIndex()];
            dri.Ev1Mv2(a.getPosition(), coordinateDefinition.getLatticePosition(a));
            box.getBoundary().nearestImage(dri);
            Fdr += F.dot(dri);
            dFdeVdr += dFdeV[a.getLeafIndex()].dot(dri);
        }

        double T2 = T * T;

        //U
        x[0] = U / N - uShift;
        x[1] = U / N + 3.0 / 2.0 * (N - 1.0) / N * T + 1.0 / 2.0 / N * Fdr - uShift;

        //P
        x[2] = rho * T - virial / (3 * V) - pShift;
        x[3] = 3.0 * (N - 1.0) / V * T * gV - virial / (3 * V) + mV * Fdr / V + T / V - pShift;

        //Cv
        x[4] = x[0] * x[0] * N / T2;
        x[5] = 3.0 / 2.0 * (N - 1.0) / N - 1.0 / 4.0 * (Fdr + drHdr) / T / N + x[1] * x[1] * N /  T2;

        //B
        x[6] = rho * T + virial2 / V - x[2] * x[2] * V / T;
        x[7] = - 3.0 * (N - 1) / V * T * gVV + (virial2 + mV * mV * drHdr - mVV * Fdr - 2.0 * mV * dFdeVdr) / V + T / V - x[3] * x[3] * V / T;

        //G
        x[8] = rho + x[0] * x[2] * N / T2;
        x[9] = 3.0 * (N - 1) * gV / V + (gV * Fdr - mV * drHdr + dFdeVdr) / 2.0 / V / T + 1 / V + x[1] * x[3] * N / T2;

        return data;
    }

    @Override
    //pairCompute called by potentialcompute
    public void pairCompute(int i, int j, Vector rij, double[] u012) { //rij = rj - ri (already NN)
        double du = u012[1];
        double d2u = u012[2];
        double rij2 = rij.squared();
        double rij4 = rij2 * rij2;
        IAtom iAtom = box.getLeafList().get(i);
        IAtom jAtom = box.getLeafList().get(j);
        dri.Ev1Mv2(iAtom.getPosition(), latticePositions[i]);
        box.getBoundary().nearestImage(dri);
        drj.Ev1Mv2(jAtom.getPosition(), latticePositions[j]);
        box.getBoundary().nearestImage(drj);
        drij.Ev1Mv2(drj, dri);
        drHdr += du / rij2 * drij.dot(drij) + (d2u - du) / rij4 * drij.dot(rij) * drij.dot(rij);
    }

    public void pairComputeHessian(int i, int j, Tensor Hij) {
        IAtom iAtom = box.getLeafList().get(i);
        IAtom jAtom = box.getLeafList().get(j);
        dri.Ev1Mv2(iAtom.getPosition(), latticePositions[i]);
        drj.Ev1Mv2(jAtom.getPosition(), latticePositions[j]);
        box.getBoundary().nearestImage(dri);
        box.getBoundary().nearestImage(drj);

    //drHdr
        Vector tmpV = space.makeVector();
        tmpV.E(drj);
        Hij.transform(tmpV); //Hij.drj
        drHdr += 2.0 * dri.dot(tmpV);
        //self term: dri*Hij*dri
        tmpV.E(dri);
        Hij.transform(tmpV);
        drHdr -= dri.dot(tmpV);
        //off diagonal: drj*Hij*drj
        tmpV.E(drj);
        Hij.transform(tmpV);
        drHdr -= drj.dot(tmpV);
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

}