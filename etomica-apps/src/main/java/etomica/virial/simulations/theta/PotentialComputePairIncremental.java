/* This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at http://mozilla.org/MPL/2.0/. */

package etomica.virial.simulations.theta;

import etomica.atom.IAtom;
import etomica.atom.IAtomList;
import etomica.box.Box;
import etomica.potential.BondingInfo;
import etomica.potential.IPotential2;
import etomica.potential.compute.NeighborManager;
import etomica.potential.compute.PotentialCallback;
import etomica.potential.compute.PotentialComputePair;
import etomica.species.SpeciesManager;

/**
 * PotentialComputePair for isolated flexible molecules (a single star polymer) whose
 * computeAll(false) is updated incrementally instead of summing every pair, using the same
 * ideas as {@link PotentialMoleculePairStar}.
 * <p>
 * MC moves such as MCMoveClusterAngle call computeAll before and after every trial, and a trial
 * moves only a few atoms.  This class keeps the last numStates calculations (positions and pair
 * energy).  A new call compares positions with each stored calculation and starts from the one
 * with the fewest moved atoms (set M):
 * <ul>
 * <li>if no atom moved (the call before a trial, after a rejected or accepted one), the stored
 * energy is returned;</li>
 * <li>otherwise the energy changes by the sum, over pairs with at least one atom in M, of the new
 * minus the old pair energy.  Pairs of a moved atom with unmoved atoms are found with a grid of
 * the unmoved atoms (cell size at least the cutoff), so the cost scales with |M|.  Atoms of types
 * with an infinite-range potential (the core) interact with every atom and are handled
 * directly.</li>
 * </ul>
 * A full sum is done every fullInterval calls, when most atoms moved, and when an update would
 * lose precision (large terms cancelling, or infinite/NaN terms from overlaps).  With
 * debugCount > 0 the next debugCount incremental results are checked against a full sum.
 * <p>
 * Only computeAll(false) without a callback is incremental; anything else (forces, callbacks)
 * goes to PotentialComputePair.  The per-atom energies of PotentialComputePair (used by
 * computeOne / computeOneOld) are not maintained by incremental calls, so this is only for
 * moves that use computeAll.  Distances are plain differences (no periodic images), and all
 * atoms are assumed to be in one molecule's interaction set (as with NeighborManagerIntra
 * for a single molecule); pairs skipped by bondingInfo are skipped here too.
 */
public class PotentialComputePairIncremental extends PotentialComputePair {

    protected final BondingInfo bondingInfo;
    protected int n;
    protected int[] type;
    protected IAtom[] atomArr;
    protected boolean[] isLong;      // type has an infinite-range potential
    protected int[] longList;
    protected int nLong;
    protected double rc;             // largest finite range
    protected boolean anySkip;

    protected double[][] states;     // positions
    protected double[] stateU;       // pair energy (no truncation correction)
    protected long[] stateUsed;
    protected int numStates = 2;
    protected long callCount;

    protected boolean[] moved;
    protected int[] movedList;
    protected double[] rNow;
    // grid of unmoved, finite-range atoms
    protected int[] cellStart = new int[0], cellAtoms = new int[0], atomCellTmp = new int[0];
    protected final double[] gMin = new double[3], gHInv = new double[3];
    protected final int[] gNc = new int[3];
    protected int maxCellsPerDim = 64;

    public int fullInterval = 10000;
    /** a full sum is done instead of an update when more than this fraction of atoms moved */
    public double maxMovedFraction = 0.5;
    public long debugCount = 0;
    public double debugTolerance = 1e-8;
    public long numFull, numIncremental, numUnchanged, sumMoved;

    public static final double MOVE_TOLERANCE = 1e-12;

    public PotentialComputePairIncremental(SpeciesManager sm, Box box, NeighborManager neighborManager,
                                           IPotential2[][] pairPotentials, BondingInfo bondingInfo) {
        super(sm, box, neighborManager, pairPotentials);
        this.bondingInfo = bondingInfo;
    }

    public void setNumStates(int numStates) {
        if (numStates < 1) throw new IllegalArgumentException("need at least one stored state");
        this.numStates = numStates;
        n = -1;
    }

    protected void setup() {
        IAtomList atoms = box.getLeafList();
        n = atoms.size();
        type = new int[n];
        atomArr = new IAtom[n];
        int nTypes = pairPotentials.length;
        boolean[] longType = new boolean[nTypes];
        rc = 0;
        for (int i = 0; i < nTypes; i++) {
            for (int j = 0; j < nTypes; j++) {
                IPotential2 p = pairPotentials[i][j];
                if (p == null) continue;
                double r = p.getRange();
                if (Double.isInfinite(r)) {
                    longType[i] = longType[j] = true;
                }
                else rc = Math.max(rc, r);
            }
        }
        isLong = new boolean[n];
        longList = new int[n];
        nLong = 0;
        anySkip = false;
        for (int i = 0; i < n; i++) {
            IAtom a = atoms.get(i);
            atomArr[i] = a;
            type[i] = a.getType().getIndex();
            isLong[i] = longType[type[i]];
            if (isLong[i]) longList[nLong++] = i;
        }
        for (int i = 0; i < n && !anySkip; i++) {
            for (int j = i + 1; j < n; j++) {
                if (bondingInfo.skipBondedPair(false, atomArr[i], atomArr[j])) {
                    anySkip = true;
                    break;
                }
            }
        }
        states = new double[numStates][3 * n];
        stateU = new double[numStates];
        stateUsed = new long[numStates];
        java.util.Arrays.fill(stateUsed, -1);
        moved = new boolean[n];
        movedList = new int[n];
        rNow = new double[3 * n];
        atomCellTmp = new int[n];
        cellAtoms = new int[n];
    }

    @Override
    public double computeAll(boolean doForces, PotentialCallback pc) {
        if (doForces || pc != null) {
            n = -1;   // positions may change outside our control; start over next time
            return super.computeAll(doForces, pc);
        }
        if (n != box.getLeafList().size()) setup();
        callCount++;
        for (int i = 0; i < n; i++) {
            atomArr[i] = box.getLeafList().get(i);
            int i3 = 3 * i;
            rNow[i3] = atomArr[i].getPosition().getX(0);
            rNow[i3 + 1] = atomArr[i].getPosition().getX(1);
            rNow[i3 + 2] = atomArr[i].getPosition().getX(2);
        }

        // find the stored calculation with the fewest moved atoms
        int best = -1, bestMoved = n + 1;
        for (int s = 0; s < numStates; s++) {
            if (stateUsed[s] < 0) continue;
            int m = countMoved(states[s], bestMoved);
            if (m < bestMoved) {
                bestMoved = m;
                best = s;
            }
        }

        double u;
        boolean full = best < 0 || callCount % fullInterval == 0 || bestMoved > maxMovedFraction * n;
        if (!full && bestMoved == 0) {
            numUnchanged++;
            stateUsed[best] = callCount;
            u = stateU[best];
            checkDebug(u, "unchanged");
            return finish(u, -1);
        }
        u = Double.NaN;
        if (!full) {
            markMoved(states[best]);
            u = update(states[best], stateU[best], bestMoved);
            if (Double.isNaN(u)) full = true;
            else {
                numIncremental++;
                sumMoved += bestMoved;
            }
        }
        if (full) {
            numFull++;
            u = fullSum();
        }
        checkDebug(u, full ? "full sum" : "incremental, moved " + bestMoved);
        // store, replacing the least recently used calculation other than the base
        int slot = -1;
        long oldest = Long.MAX_VALUE;
        for (int s = 0; s < numStates; s++) {
            if (s == best && numStates > 1) continue;
            if (stateUsed[s] < oldest) {
                oldest = stateUsed[s];
                slot = s;
            }
        }
        System.arraycopy(rNow, 0, states[slot], 0, 3 * n);
        stateU[slot] = u;
        stateUsed[slot] = callCount;
        if (best >= 0) stateUsed[best] = callCount;
        return finish(u, slot);
    }

    /**
     * With debugCount > 0, compares the pair energy uPair (plus the truncation correction) with
     * PotentialComputePair's own sum over all pairs, and throws on a mismatch.
     */
    protected void checkDebug(double uPair, String how) {
        if (debugCount <= 0) return;
        debugCount--;
        double uRef = super.computeAll(false, null);
        double[] uCor = new double[1], duCor = new double[1];
        computeAllTruncationCorrection(uCor, duCor);
        double uMine = uPair + uCor[0];
        if (!(Math.abs(uMine - uRef) <= debugTolerance * (1 + Math.abs(uRef)))) {
            throw new RuntimeException("energy " + uMine + " but PotentialComputePair gives " + uRef + " (" + how + ")");
        }
    }

    protected double finish(double uPair, int slot) {
        double[] uCor = new double[1], duCor = new double[1];
        computeAllTruncationCorrection(uCor, duCor);
        energyTot = uPair + uCor[0];
        virialTot = Double.NaN;
        return energyTot;
    }

    protected int countMoved(double[] rOld, int stopAt) {
        int m = 0;
        for (int i = 0; i < n; i++) {
            if (atomMoved(rOld, i)) {
                m++;
                if (m >= stopAt) return m;
            }
        }
        return m;
    }

    protected void markMoved(double[] rOld) {
        for (int i = 0; i < n; i++) moved[i] = atomMoved(rOld, i);
    }

    protected boolean atomMoved(double[] rOld, int i) {
        int i3 = 3 * i;
        for (int d = 0; d < 3; d++) {
            double a = rOld[i3 + d], b = rNow[i3 + d];
            if (a != b && Math.abs(a - b) > MOVE_TOLERANCE * (1 + Math.abs(a))) return true;
        }
        return false;
    }

    protected double pairU(double[] ri, int i3, double[] rj, int j3, int ti, int tj) {
        IPotential2 p = pairPotentials[ti][tj];
        if (p == null) return 0;
        double dx = rj[j3] - ri[i3], dy = rj[j3 + 1] - ri[i3 + 1], dz = rj[j3 + 2] - ri[i3 + 2];
        return p.u(dx * dx + dy * dy + dz * dz);
    }

    protected boolean skip(int i, int j) {
        return anySkip && bondingInfo.skipBondedPair(false, atomArr[i], atomArr[j]);
    }

    /** sum over all pairs at the current positions */
    protected double fullSum() {
        double u = 0;
        for (int i = 0; i < n; i++) {
            for (int j = i + 1; j < n; j++) {
                if (skip(i, j)) continue;
                u += pairU(rNow, 3 * i, rNow, 3 * j, type[i], type[j]);
            }
        }
        return u;
    }

    /**
     * Energy at the current positions from the stored calculation (rOld, uOld), given the moved
     * atoms.  Returns NaN if the update would lose precision.
     */
    protected double update(double[] rOld, double uOld, int nMoved) {
        int nm = 0;
        for (int i = 0; i < n; i++) if (moved[i]) movedList[nm++] = i;
        buildGrid();
        double sumNew = 0, sumOld = 0, sumAbs = 0;
        for (int a = 0; a < nm; a++) {
            int i = movedList[a];
            int i3 = 3 * i, ti = type[i];
            // moved-moved pairs (each once)
            for (int b = a + 1; b < nm; b++) {
                int j = movedList[b];
                if (skip(i, j)) continue;
                double un = pairU(rNow, i3, rNow, 3 * j, ti, type[j]);
                double uo = pairU(rOld, i3, rOld, 3 * j, ti, type[j]);
                sumNew += un;
                sumOld += uo;
                sumAbs += Math.abs(un) + Math.abs(uo);
            }
            if (isLong[i]) {
                // a long-range atom interacts with every unmoved atom
                for (int j = 0; j < n; j++) {
                    if (moved[j] || skip(i, j)) continue;
                    double un = pairU(rNow, i3, rNow, 3 * j, ti, type[j]);
                    double uo = pairU(rOld, i3, rNow, 3 * j, ti, type[j]);
                    sumNew += un;
                    sumOld += uo;
                    sumAbs += Math.abs(un) + Math.abs(uo);
                }
                continue;
            }
            // unmoved long-range atoms
            for (int c = 0; c < nLong; c++) {
                int j = longList[c];
                if (moved[j] || skip(i, j)) continue;
                double un = pairU(rNow, i3, rNow, 3 * j, ti, type[j]);
                double uo = pairU(rOld, i3, rNow, 3 * j, ti, type[j]);
                sumNew += un;
                sumOld += uo;
                sumAbs += Math.abs(un) + Math.abs(uo);
            }
            // unmoved finite-range atoms near the new and the old position
            double[] s = gridSum(i, rNow, i3);
            sumNew += s[0];
            sumAbs += s[1];
            s = gridSum(i, rOld, i3);
            sumOld += s[0];
            sumAbs += s[1];
        }
        double u = uOld + (sumNew - sumOld);
        if (Double.isNaN(u) || Double.isInfinite(u) || Double.isInfinite(sumAbs) || Double.isNaN(sumAbs)) return Double.NaN;
        double scale = Math.max(Math.abs(uOld), sumAbs);
        if (scale > 1e4 * (1 + Math.abs(u))) return Double.NaN;
        return u;
    }

    protected final double[] gridResult = new double[2];

    /** sum (and sum of |u|) of atom i, at ri[i3..], with the unmoved finite-range atoms in the grid */
    protected double[] gridSum(int i, double[] ri, int i3) {
        double x = ri[i3], y = ri[i3 + 1], z = ri[i3 + 2];
        int cx = cellCoord(x, 0), cy = cellCoord(y, 1), cz = cellCoord(z, 2);
        int ti = type[i];
        double sum = 0, sumAbs = 0;
        for (int ix = Math.max(cx - 1, 0); ix <= Math.min(cx + 1, gNc[0] - 1); ix++) {
            for (int iy = Math.max(cy - 1, 0); iy <= Math.min(cy + 1, gNc[1] - 1); iy++) {
                for (int iz = Math.max(cz - 1, 0); iz <= Math.min(cz + 1, gNc[2] - 1); iz++) {
                    int c = (ix * gNc[1] + iy) * gNc[2] + iz;
                    for (int k = cellStart[c], kEnd = cellStart[c + 1]; k < kEnd; k++) {
                        int j = cellAtoms[k];
                        if (skip(i, j)) continue;
                        double uij = pairU(ri, i3, rNow, 3 * j, ti, type[j]);
                        sum += uij;
                        sumAbs += Math.abs(uij);
                    }
                }
            }
        }
        gridResult[0] = sum;
        gridResult[1] = sumAbs;
        return gridResult;
    }

    protected int cellCoord(double x, int k) {
        int ix = (int) Math.floor((x - gMin[k]) * gHInv[k]);
        return ix < 0 ? 0 : (ix >= gNc[k] ? gNc[k] - 1 : ix);
    }

    /**
     * Grid of the unmoved finite-range atoms at the current positions.  Cells are at least rc
     * wide, so all atoms within rc of a point are in its cell or the adjacent ones (also for
     * points outside the grid, which use the nearest edge cell).
     */
    protected void buildGrid() {
        double[] lo = {Double.POSITIVE_INFINITY, Double.POSITIVE_INFINITY, Double.POSITIVE_INFINITY};
        double[] hi = {Double.NEGATIVE_INFINITY, Double.NEGATIVE_INFINITY, Double.NEGATIVE_INFINITY};
        int count = 0;
        for (int i = 0; i < n; i++) {
            if (moved[i] || isLong[i]) continue;
            count++;
            for (int k = 0; k < 3; k++) {
                double x = rNow[3 * i + k];
                if (x < lo[k]) lo[k] = x;
                if (x > hi[k]) hi[k] = x;
            }
        }
        if (count == 0) {
            gNc[0] = gNc[1] = gNc[2] = 1;
            gMin[0] = gMin[1] = gMin[2] = 0;
            gHInv[0] = gHInv[1] = gHInv[2] = 1;
            if (cellStart.length < 2) cellStart = new int[2];
            cellStart[0] = cellStart[1] = 0;
            return;
        }
        for (int k = 0; k < 3; k++) {
            double extent = hi[k] - lo[k];
            int nc = (int) Math.floor(extent / rc);
            nc = Math.max(1, Math.min(maxCellsPerDim, nc));
            gNc[k] = nc;
            gMin[k] = lo[k];
            gHInv[k] = extent > 0 ? nc / extent : 1;
        }
        int nCells = gNc[0] * gNc[1] * gNc[2];
        if (cellStart.length < nCells + 1) cellStart = new int[nCells + 1];
        java.util.Arrays.fill(cellStart, 0, nCells + 1, 0);
        for (int i = 0; i < n; i++) {
            if (moved[i] || isLong[i]) continue;
            int i3 = 3 * i;
            int c = (cellCoord(rNow[i3], 0) * gNc[1] + cellCoord(rNow[i3 + 1], 1)) * gNc[2] + cellCoord(rNow[i3 + 2], 2);
            atomCellTmp[i] = c;
            cellStart[c + 1]++;
        }
        // prefix sums: atoms of cell c go in cellAtoms[cellStart[c] .. cellStart[c+1]-1]
        for (int c = 0; c < nCells; c++) cellStart[c + 1] += cellStart[c];
        if (cellFill.length < nCells) cellFill = new int[nCells];
        System.arraycopy(cellStart, 0, cellFill, 0, nCells);
        for (int i = 0; i < n; i++) {
            if (moved[i] || isLong[i]) continue;
            cellAtoms[cellFill[atomCellTmp[i]]++] = i;
        }
    }

    protected int[] cellFill = new int[0];
}
