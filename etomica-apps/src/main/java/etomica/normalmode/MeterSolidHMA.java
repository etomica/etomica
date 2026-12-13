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

public class MeterSolidHMA implements IDataSourcePotential, PotentialCallback {
    protected final DataTag tag;
    protected DataInfoDoubleArray dataInfo;
    protected DataDoubleArray data;
    protected final PotentialCompute potentialMaster;
    protected double T;
    protected double latticeEnergy, latticePressure;
    protected final Box box;
    protected double pRes, bpHarm;
    protected final CoordinateDefinition coordinteDefinition;
    protected double drHdr;
    protected final Space space;
    protected double uShift, Pshift;
    protected double virial2;
    protected double gV, gVV, mV, mVV;
    protected double mT, mVT;
    protected Vector dri, drj, drij;
    protected boolean callComputeAll = true;

    public MeterSolidHMA(Space space, PotentialCompute potentialCompute, CoordinateDefinition coordinateDefinition, double[] elasticParams, double T) {
        int nData = 10;
        this.coordinteDefinition = coordinateDefinition;
        tag = new DataTag();
        this.potentialMaster = potentialCompute;
        this.space = space;
        this.T = T;
        box = coordinateDefinition.getBox();

        latticeEnergy = potentialCompute.computeAll(false);
        latticePressure = -potentialCompute.getLastVirial() / (3 * box.getBoundary().volume());

        dataInfo = new DataInfoDoubleArray("Stuff", Null.DIMENSION, new int[]{nData});
        dataInfo.addTag(tag);
        data = new DataDoubleArray(nData);

        gV = elasticParams[0];
        gVV = elasticParams[1];

        mV = gV - 1.0 / 3.0;
        mVV = gVV + gV * gV + 2.0 / 9.0;
        mT = 1.0 / 2.0 / T;
        mVT = mT * (mV + 1.0 / 3.0);

        this.uShift = 0;
        this.Pshift = 0;

        dri = space.makeVector();
        drj = space.makeVector();
        drij = space.makeVector();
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
        double V = box.getBoundary().volume();
        int N = box.getMoleculeList().size();
        double rho = N / V;
        double virial = potentialMaster.getLastVirial();
        double virial2 = potentialMaster.getLastVirial2();
        Vector[] forces = potentialMaster.getForces();
        Vector[] dFdeV = potentialMaster.getdFdeV();

        double dFdeVdr = 0;

        IAtomList atoms = box.getLeafList();
        for (IAtom a : atoms) {
            Vector F = forces[a.getLeafIndex()];
            dri.Ev1Mv2(a.getPosition(), coordinteDefinition.getLatticePosition(a));
            box.getBoundary().nearestImage(dri);

            Fdr += F.dot(dri);
            dFdeVdr += dFdeV[a.getLeafIndex()].dot(dri);
        }

        double T2 = T * T;

        //U
        x[0] = U - uShift;
        x[1] = U + 3.0 / 2.0 * (N - 1.0) * T + 1.0 / 2.0 * Fdr - uShift;

        //P
        x[2] = rho * T - virial / (3 * V) - Pshift;
        x[3] = 3.0 * (N - 1.0) / V * T * gV - virial / (3 * V) + mV * Fdr / V + T / V - Pshift;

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
    //pairCompute called by potentialcompute
    public void pairCompute(int iAtom, int jAtom, Vector rij, double[] u012) { //rij = rj - ri
//        if (iAtom < jAtom) System.out.println("Hessian: " + iAtom + "  " + jAtom);
        double du = u012[1];
        double d2u = u012[2];
        double rij2 = rij.squared();

        IAtom ia = box.getLeafList().get(iAtom);
        IAtom ja = box.getLeafList().get(jAtom);

        dri.Ev1Mv2(ia.getPosition(), coordinteDefinition.getLatticePosition(ia));
        box.getBoundary().nearestImage(dri);
        drj.Ev1Mv2(ja.getPosition(), coordinteDefinition.getLatticePosition(ja));
        box.getBoundary().nearestImage(drj);
        drij.Ev1Mv2(drj, dri);

        drHdr += r1Hr2(rij, drij, drij, du, d2u);
    }

    public void pairComputeHessian(int i, int j, Tensor Hij) {
        IAtom ai = box.getLeafList().get(i);
        IAtom aj = box.getLeafList().get(j);
        dri.Ev1Mv2(ai.getPosition(), coordinteDefinition.getLatticePosition(ai));
        drj.Ev1Mv2(aj.getPosition(), coordinteDefinition.getLatticePosition(aj));
        box.getBoundary().nearestImage(dri);
        box.getBoundary().nearestImage(drj);

    //drHdr
        Vector tmpV = space.makeVector();
        tmpV.E(drj);
        Hij.transform(tmpV); //Hij.drj
        drHdr += 2.0*dri.dot(tmpV);
        //self term
        //dri.Hij.dri
        tmpV.E(dri);
        Hij.transform(tmpV);
        drHdr -= dri.dot(tmpV);
        //drj.Hij.drj
        tmpV.E(drj);
        Hij.transform(tmpV);
        drHdr -= drj.dot(tmpV);
    }

    protected double r1Hr2(Vector rij, Vector r1ij, Vector r2ij, double du, double d2u) { //r1.H.r2
        double rij2 = rij.squared();
        double r1Hr2 = du / rij2 * r1ij.dot(r2ij) + (d2u - du) / rij2 / rij2 * r1ij.dot(rij) * (r2ij.dot(rij));
        return r1Hr2;
    }

    public void setShift(double uShift, double Pshift) {
        this.uShift = uShift;
        this.Pshift = Pshift;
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