/* This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at http://mozilla.org/MPL/2.0/. */

package etomica.normalmode;

import etomica.atom.IAtom;
import etomica.box.Box;
import etomica.data.*;
import etomica.data.types.DataDoubleArray;
import etomica.data.types.DataDoubleArray.DataInfoDoubleArray;
import etomica.nbr.list.PotentialMasterList;
import etomica.potential.compute.PotentialCompute;
import etomica.potential.compute.PotentialComputeEAM;
import etomica.space.Space;
import etomica.space.Vector;
import etomica.units.dimensions.Null;

public class MeterSolidHMAFD implements IDataSource {

    protected Vector[] latticePositions;
    protected final DataDoubleArray data;
    protected final DataInfoDoubleArray dataInfo;
    protected final DataTag tag;
    protected final Space space;
    protected final CoordinateDefinition coordinateDefinition;
    protected double V, Vm, Vp;
    protected double rho;
    protected int N, nCells;
    protected double gV, gVV;
    protected Vector dri;
    protected final double T;
    protected PotentialCompute potentialMaster0, potentialMasterP, potentialMasterM;
    protected Vector[] rOrig;
    protected double scaleBetaM, scaleBetaP;
    protected double scaleVmAffine, scaleVpAffine, scaleVmHMA, scaleVpHMA;
    protected double beta, betaP, betaM;
    protected double debeta, deV;
    protected Box box0, boxP, boxM;
    protected double uShift, pShift;
    protected double U_0;

    public MeterSolidHMAFD(Space space, PotentialCompute potentialMaster0, PotentialCompute potentialMasterP, PotentialCompute potentialMasterM, CoordinateDefinition coordinateDefinition, double T, double[] elasticParams, double debeta, double deV) {
        int nData = 10;
        this.space = space;
        this.coordinateDefinition = coordinateDefinition;
        this.potentialMaster0 = potentialMaster0;
        this.potentialMasterP = potentialMasterP;
        this.potentialMasterM = potentialMasterM;
        this.T = T;
        if (potentialMaster0 instanceof PotentialMasterList) {
            this.box0 = ((PotentialMasterList) this.potentialMaster0).getNeighborManager().getBox();
            this.boxP = ((PotentialMasterList) this.potentialMasterP).getNeighborManager().getBox();
            this.boxM = ((PotentialMasterList) this.potentialMasterM).getNeighborManager().getBox();
        } else if (potentialMaster0 instanceof PotentialComputeEAM) {
            this.box0 = ((PotentialComputeEAM) this.potentialMaster0).getBox();
            this.boxP = ((PotentialComputeEAM) this.potentialMasterP).getBox();
            this.boxM = ((PotentialComputeEAM) this.potentialMasterM).getBox();
        }

        data = new DataDoubleArray(nData);
        dataInfo = new DataInfoDoubleArray("stuff", Null.DIMENSION, new int[]{nData});
        tag = new DataTag();
        dataInfo.addTag(tag);

        // dbeta
        beta = 1 / this.T;
        this.debeta = debeta;
        betaP = beta * (1 + this.debeta);
        betaM = beta * (1 - this.debeta);
        double mb = - 1/2.0;
        double mbb = 3/4.0;
        scaleBetaP = Math.sqrt(beta / betaP);
        scaleBetaM = Math.sqrt(beta / betaM);
        scaleBetaP = 1 + mb * debeta;
        scaleBetaM = 1 - mb * debeta;

        //dV
        this.deV = deV;
        V = box0.getBoundary().volume();
        N = box0.getLeafList().size();
        rho = N / V;
        Vp = V * (1 + deV);
        Vm = V * (1 - deV);
        scaleVpAffine = Math.pow(Vp / V, 1.0 / 3.0);
        scaleVmAffine = Math.pow(Vm / V, 1.0 / 3.0);

        gV   = elasticParams[0];
        gVV  = elasticParams[1];

        scaleVpHMA = Math.exp( gV * deV + 1.0 / 2.0 * gVV * deV * deV);
        scaleVmHMA = Math.exp(-gV * deV + 1.0 / 2.0 * gVV * deV * deV);

        dri = space.makeVector();
        rOrig = box0.getSpace().makeVectorArray(box0.getLeafList().size());

        latticePositions = box0.getSpace().makeVectorArray(N);

        this.uShift = 0;
        this.pShift = 0;
    }


    public IData getData() {
        double[] x = data.getData();
        Vector rCOM = space.makeVector();
        for (IAtom atom : box0.getLeafList()) {
            int iAtom = atom.getLeafIndex();
            rOrig[iAtom].E(atom.getPosition());
            rCOM.PE(atom.getPosition());
        }
        rCOM.TE(1.0 / N);
        for (IAtom atom : box0.getLeafList()) {
            int iAtom = atom.getLeafIndex();
            latticePositions[iAtom].Ev1Pv2(coordinateDefinition.getLatticePosition(atom), rCOM);
        }

        U_0 = potentialMaster0.computeAll(false);

        double[] dbUdebm = dbUdebm();
        double[] dUdeVc = dUdeVc();
        double[] dUdeVm = dUdeVm();
        double T2 = T * T;
        //U
        x[0] = U_0 / N - uShift;
        x[1] = 3.0 * (N - 1.0) / N / 2.0 / beta  + dbUdebm[0] / N / beta - uShift;

        //P
        x[2] = rho * T - dUdeVc[0] / V - pShift;
        double Pm = 3.0 * (N - 1.0) / V * gV * T - dUdeVm[0] / V + T / V;
        x[3] = Pm  - pShift;

        //Cv
        x[4] = x[0] * x[0] * N / T2 ;
        x[5] = 3.0 / 2.0 * (N - 1.0) / N - dbUdebm[1] / N + x[1] * x[1] * N / T2;

        //B
        x[6] = dUdeVc[1] / V + rho * T - x[2] * x[2] * V / T;
        x[7] = dUdeVm[1] / V - 3.0 * (N - 1.0) / V * T * gVV  - x[3] * x[3] * V / T + T / V;

        // G
        x[8] = rho + x[0] * x[2] * N / T2;
        x[9] = dUdeVm[2] / V + x[1] * x[3] * N / T2  + Pm / T;

        return data;
    }


    public double[] dbUdebm() {
        // +dbeta
        for (IAtom atom : box0.getLeafList()) {
            int iAtom = atom.getLeafIndex();
            dri.Ev1Mv2(box0.getLeafList().get(iAtom).getPosition(), latticePositions[iAtom]);
            dri.TE(scaleBetaP);
            atom.getPosition().Ev1Pv2(latticePositions[atom.getLeafIndex()], dri);
        }
        double U_p = potentialMaster0.computeAll(false);

        // -dbeta
        for (IAtom atom : box0.getLeafList()) {
            int iAtom = atom.getLeafIndex();
            dri.Ev1Mv2(box0.getLeafList().get(iAtom).getPosition(), latticePositions[iAtom]);
            dri.TE(scaleBetaM / scaleBetaP);
            atom.getPosition().Ev1Pv2(latticePositions[atom.getLeafIndex()], dri);
        }
        double U_m = potentialMaster0.computeAll(false);

        for (IAtom atom : box0.getLeafList()) {
            int iAtom = atom.getLeafIndex();
            atom.getPosition().E(rOrig[iAtom]);
        }

        double dbUdebm = (betaP * U_p - betaM * U_m) / (2.0 * debeta);
        double d2bUdeb2 = (betaP * U_p - 2.0 * beta * U_0 + betaM * U_m) / (debeta * debeta);

        return new double[]{dbUdebm, d2bUdeb2};
    }


    public double[] dUdeVc() {
        // +dV
        for (IAtom atom : boxP.getLeafList()) {
            int iAtom = atom.getLeafIndex();
            atom.getPosition().Ea1Tv1(scaleVpAffine, box0.getLeafList().get(iAtom).getPosition());
        }
        double U_p = potentialMasterP.computeAll(false);

        for (IAtom atom : boxM.getLeafList()) {
            int iAtom = atom.getLeafIndex();
            atom.getPosition().Ea1Tv1(scaleVmAffine, box0.getLeafList().get(iAtom).getPosition());
        }
        double U_m = potentialMasterM.computeAll(false);

        double dUdeV = (U_p - U_m) / 2.0 / deV;
        double d2UdeV2 = (U_p - 2.0 * U_0 +  U_m) / deV / deV;

        return new double[] {dUdeV, d2UdeV2};
    }


    public double[] dUdeVm() {
        // +deV
        for (IAtom atom : boxP.getLeafList()) {
            int iAtom = atom.getLeafIndex();
            atom.getPosition().Ea1Tv1(scaleVpAffine, latticePositions[iAtom]);
            dri.Ev1Mv2(box0.getLeafList().get(iAtom).getPosition(), latticePositions[iAtom]);
            dri.TE(scaleVpHMA);
            atom.getPosition().PE(dri);
        }
        double U_p = potentialMasterP.computeAll(false);

        // -deV
        for (IAtom atom : boxM.getLeafList()) {
            int iAtom = atom.getLeafIndex();
            atom.getPosition().Ea1Tv1(scaleVmAffine, latticePositions[iAtom]);
            dri.Ev1Mv2(box0.getLeafList().get(iAtom).getPosition(), latticePositions[iAtom]);
            dri.TE(scaleVmHMA);
            atom.getPosition().PE(dri);
        }

        double U_m = potentialMasterM.computeAll(false);

        double dUdeV = (U_p - U_m) / 2.0 / deV;
        double d2UdeV2 = (U_p - 2.0 * U_0 + U_m) / deV / deV;

        //Cross derivatives for gamma_V

        //+deV +dbeta
        for (IAtom atom : boxP.getLeafList()) {
            int iAtom = atom.getLeafIndex();
            atom.getPosition().Ea1Tv1(scaleVpAffine, latticePositions[iAtom]);
            dri.Ev1Mv2(box0.getLeafList().get(iAtom).getPosition(), latticePositions[iAtom]);
            dri.TE(scaleBetaP * scaleVpHMA);
            atom.getPosition().PE(dri);
        }
        double U_pp = potentialMasterP.computeAll(false);

        //+deV -dbeta
        for (IAtom atom : boxP.getLeafList()) {
            int iAtom = atom.getLeafIndex();
            atom.getPosition().Ea1Tv1(scaleVpAffine, latticePositions[iAtom]);
            dri.Ev1Mv2(box0.getLeafList().get(iAtom).getPosition(), latticePositions[iAtom]);
            dri.TE(scaleBetaM * scaleVpHMA);
            atom.getPosition().PE(dri);
        }
        double U_pm = potentialMasterP.computeAll(false);

        //-deV +dbeta
        for (IAtom atom : boxM.getLeafList()) {
            int iAtom = atom.getLeafIndex();
            atom.getPosition().Ea1Tv1(scaleVmAffine, latticePositions[iAtom]);
            dri.Ev1Mv2(box0.getLeafList().get(iAtom).getPosition(), latticePositions[iAtom]);
            dri.TE(scaleBetaP * scaleVmHMA);
            atom.getPosition().PE(dri);
        }
        double U_mp = potentialMasterM.computeAll(false);

        //-deV -dbeta
        for (IAtom atom : boxM.getLeafList()) {
            int iAtom = atom.getLeafIndex();
            atom.getPosition().Ea1Tv1(scaleVmAffine, latticePositions[iAtom]);
            dri.Ev1Mv2(box0.getLeafList().get(iAtom).getPosition(), latticePositions[iAtom]);
            dri.TE(scaleBetaM * scaleVmHMA);
            atom.getPosition().PE(dri);
        }
        double U_mm = potentialMasterM.computeAll(false);

        double d2UdeVdebeta = (betaP * U_pp - betaM * U_pm - betaP * U_mp + betaM * U_mm) / ( 4.0 * deV * debeta);

        return new double[] {dUdeV, d2UdeV2, d2UdeVdebeta};
    }

    public DataTag getTag() {
        return tag;
    }

    public IDataInfo getDataInfo() {
        return dataInfo;
    }

    public void setShift(double uShift, double pShift) {
        this.uShift = uShift;
        this.pShift = pShift;
    }
}