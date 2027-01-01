/* This Source Code Form is subject to the terms of the Mozilla Public
 * License, v. 2.0. If a copy of the MPL was not distributed with this
 * file, You can obtain one at http://mozilla.org/MPL/2.0/. */
package etomica.zeno;

import etomica.atom.IAtom;
import etomica.atom.IAtomList;
import etomica.box.Box;
import etomica.space.Vector;
import etomica.space3d.Vector3D;
import etomica.util.random.IRandom;

/**
 * Walk-on-spheres walker outside a set of atoms (spheres or cubes), as used by ZENO.
 * <p>
 * Each step needs the distance from the walker to the nearest atom surface.  By default
 * this loops over all atoms.  With {@link #setUseGrid(boolean)} the atoms
 * are put in a grid once per configuration and each query only looks at nearby cells,
 * which gives the same distance much faster for large molecules.  Atoms with the smallest
 * diameter go in the grid; larger atoms (such as the core of a star polymer) are few and
 * are checked directly.
 * <p>
 * The grid is rebuilt at the first query after {@link #setBoundingSphere} (which MeterZENO
 * and MeterZENO2 call at the start of every sample).  If atoms are moved without calling
 * setBoundingSphere, call {@link #invalidateGrid()}.
 */
public class WalkerExterior {
    protected final IRandom random;
    protected final Box box;
    protected final double[] sigmaByType;
    public double boundingSphereRadius;
    public Vector boundingSphereCenter;
    protected double shellThickness;
    protected Shape shape = Shape.SPHERE;

    // ---- grid for the nearest-atom search ----
    protected boolean useGrid = false;
    protected boolean gridStale = true;
    /** target cell size, in units of the smallest atom diameter */
    protected double cellSizeFactor = 6.0;
    protected int maxCellsPerDim = 64;
    protected int nDirect, nGrid;
    protected double[] dirXYZ = new double[0], dirR = new double[0];   // atoms checked directly
    protected double[] gXYZ = new double[0];                            // grid atom centers, by cell
    protected double gR;                                                // radius of grid atoms (circumscribed sphere radius for cubes)
    protected double gHalf;                                             // half the diameter (sphere) or edge length (cube) of grid atoms
    protected int[] cellStart = new int[0];                             // atoms of cell c: cellStart[c] .. cellStart[c+1]-1
    protected int[] atomCell = new int[0];
    protected final double[] gMin = new double[3], gH = new double[3], gHInv = new double[3];
    protected final int[] gNc = new int[3];
    protected double gMinH, gPad;
    /** with debugCount > 0, each of the next debugCount grid queries is checked against the full loop */
    public long debugCount = 0;
    public double debugTolerance = 1e-10;

    public WalkerExterior(Box box, double[] sigmaByType, IRandom random, double boundingSphereRadius, Vector boundingSphereCenter, Shape shape) {
        this.box = box;
        this.random = random;
        this.sigmaByType = sigmaByType;
        setBoundingSphere(boundingSphereCenter, boundingSphereRadius);
        this.shape = shape;
    }

    public void setBoundingSphere(Vector center, double radius) {
        boundingSphereCenter = center;
        boundingSphereRadius = radius;
        shellThickness = 0.000001 * radius;
        gridStale = true;
    }

    /**
     * Use a grid for the nearest-atom search (spheres or cubes).  The result is the same as
     * without the grid (to round-off), only faster for large molecules.
     */
    public void setUseGrid(boolean useGrid) {
        if (useGrid && shape != Shape.SPHERE && shape != Shape.CUBE) throw new IllegalArgumentException("grid search doesn't handle shape " + shape);
        this.useGrid = useGrid;
        gridStale = true;
    }

    public boolean getUseGrid() {
        return useGrid;
    }

    /** target grid cell size, in units of the smallest atom diameter (default 6;
     *  fastest for star polymers of 240-640 beads, where much of the walk is in empty space) */
    public void setCellSizeFactor(double f) {
        if (!(f > 0)) throw new IllegalArgumentException("cell size factor must be positive");
        cellSizeFactor = f;
        gridStale = true;
    }

    /** Call this if atoms moved without a call to setBoundingSphere. */
    public void invalidateGrid() {
        gridStale = true;
    }

    protected void buildGrid() {
        IAtomList atoms = box.getLeafList();
        int n = atoms.size();
        double sMin = Double.POSITIVE_INFINITY;
        for (IAtom a : atoms) sMin = Math.min(sMin, sigmaByType[a.getType().getIndex()]);
        gHalf = 0.5 * sMin;
        gR = shape == Shape.CUBE ? Math.sqrt(3.0) * gHalf : gHalf;
        nDirect = nGrid = 0;
        if (dirXYZ.length < 3 * n) {
            dirXYZ = new double[3 * n];
            dirR = new double[n];
            gXYZ = new double[3 * n];
            atomCell = new int[n];
        }
        double[] cMin = {Double.POSITIVE_INFINITY, Double.POSITIVE_INFINITY, Double.POSITIVE_INFINITY};
        double[] cMax = {Double.NEGATIVE_INFINITY, Double.NEGATIVE_INFINITY, Double.NEGATIVE_INFINITY};
        for (IAtom a : atoms) {
            double s = sigmaByType[a.getType().getIndex()];
            Vector r = a.getPosition();
            if (s > sMin) {
                for (int k = 0; k < 3; k++) dirXYZ[3 * nDirect + k] = r.getX(k);
                dirR[nDirect++] = 0.5 * s;
            }
            else {
                for (int k = 0; k < 3; k++) {
                    double x = r.getX(k);
                    cMin[k] = Math.min(cMin[k], x);
                    cMax[k] = Math.max(cMax[k], x);
                }
                nGrid++;
            }
        }
        if (nGrid == 0) {
            gridStale = false;
            return;
        }
        double h = cellSizeFactor * sMin;
        double extentMax = 0;
        gMinH = Double.POSITIVE_INFINITY;
        for (int k = 0; k < 3; k++) {
            double extent = cMax[k] - cMin[k];
            extentMax = Math.max(extentMax, extent);
            int nc = (int) Math.ceil(extent / h);
            nc = Math.max(1, Math.min(maxCellsPerDim, nc));
            gNc[k] = nc;
            gMin[k] = cMin[k];
            gH[k] = extent > 0 ? extent / nc : h;
            gHInv[k] = 1.0 / gH[k];
            gMinH = Math.min(gMinH, gH[k]);
        }
        // cell boxes are padded by gPad so that round-off in the cell index never prunes an atom
        gPad = 1e-10 * (1 + extentMax + Math.abs(cMin[0]) + Math.abs(cMin[1]) + Math.abs(cMin[2]));
        int nCells = gNc[0] * gNc[1] * gNc[2];
        if (cellStart.length < nCells + 1) cellStart = new int[nCells + 1];
        java.util.Arrays.fill(cellStart, 0, nCells + 1, 0);
        // counting sort of the grid atoms by cell, so each cell's atoms are contiguous
        int i = 0;
        for (IAtom a : atoms) {
            if (sigmaByType[a.getType().getIndex()] > sMin) continue;
            Vector r = a.getPosition();
            int c = cellIndex(r.getX(0), r.getX(1), r.getX(2));
            atomCell[i++] = c;
            cellStart[c + 1]++;
        }
        for (int c = 0; c < nCells; c++) cellStart[c + 1] += cellStart[c];
        int[] fill = new int[nCells];
        i = 0;
        for (IAtom a : atoms) {
            if (sigmaByType[a.getType().getIndex()] > sMin) continue;
            Vector r = a.getPosition();
            int c = atomCell[i++];
            int j = cellStart[c] + fill[c]++;
            for (int k = 0; k < 3; k++) gXYZ[3 * j + k] = r.getX(k);
        }
        // drop grid atoms at exactly the same position as another atom in the same cell
        // (e.g. lattice chains); they cannot change the nearest distance
        int w = 0;
        for (int c = 0; c < nCells; c++) {
            int start = cellStart[c], end = cellStart[c + 1];
            cellStart[c] = w;
            int cellW = w;
            for (int j = start; j < end; j++) {
                double x = gXYZ[3 * j], y = gXYZ[3 * j + 1], z = gXYZ[3 * j + 2];
                boolean dup = false;
                for (int m = cellW; m < w; m++) {
                    if (gXYZ[3 * m] == x && gXYZ[3 * m + 1] == y && gXYZ[3 * m + 2] == z) {
                        dup = true;
                        break;
                    }
                }
                if (dup) continue;
                gXYZ[3 * w] = x;
                gXYZ[3 * w + 1] = y;
                gXYZ[3 * w + 2] = z;
                w++;
            }
        }
        cellStart[nCells] = w;
        nGrid = w;
        gridStale = false;
    }

    protected int cellCoord(double x, int k) {
        int ix = (int) Math.floor((x - gMin[k]) * gHInv[k]);
        return ix < 0 ? 0 : (ix >= gNc[k] ? gNc[k] - 1 : ix);
    }

    protected int cellIndex(double x, double y, double z) {
        return (cellCoord(x, 0) * gNc[1] + cellCoord(y, 1)) * gNc[2] + cellCoord(z, 2);
    }

    /**
     * Distance to the nearest atom surface (squared, as findNearestPoint returns it),
     * using the grid.
     */
    protected double findNearestPointGrid(Vector position) {
        if (gridStale) buildGrid();
        double px = position.getX(0), py = position.getX(1), pz = position.getX(2);
        double best = Double.POSITIVE_INFINITY;
        for (int i = 0; i < nDirect; i++) {
            double dx = dirXYZ[3 * i] - px, dy = dirXYZ[3 * i + 1] - py, dz = dirXYZ[3 * i + 2] - pz;
            double d = Math.sqrt(dx * dx + dy * dy + dz * dz) - dirR[i];
            if (d < best) best = d;
        }
        if (nGrid > 0 && best + gR > 0) {
            // search for atom centers closer than (best + gR); bound2 is that distance squared
            double bound = best + gR;
            double bound2 = bound * bound;
            double bound2Start = bound2;
            int cx = cellCoord(px, 0), cy = cellCoord(py, 1), cz = cellCoord(pz, 2);
            int n0 = gNc[0], n1 = gNc[1], n2 = gNc[2];
            int sMax = Math.max(n0, Math.max(n1, n2));
            for (int s = 0; s < sMax; s++) {
                if (s > 1) {
                    // every cell at Chebyshev distance s from p's cell is at least (s-1)*h away
                    double lb = (s - 1) * gMinH - gPad;
                    if (lb > 0 && lb * lb >= bound2) break;
                }
                int ixLo = Math.max(cx - s, 0), ixHi = Math.min(cx + s, n0 - 1);
                int iyLo = Math.max(cy - s, 0), iyHi = Math.min(cy + s, n1 - 1);
                for (int ix = ixLo; ix <= ixHi; ix++) {
                    double lo = gMin[0] + ix * gH[0] - gPad;
                    double hi = lo + gH[0] + 2 * gPad;
                    double ddx = px < lo ? lo - px : (px > hi ? px - hi : 0);
                    double ddx2 = ddx * ddx;
                    if (ddx2 >= bound2) continue;
                    boolean xEdge = Math.abs(ix - cx) == s;
                    for (int iy = iyLo; iy <= iyHi; iy++) {
                        lo = gMin[1] + iy * gH[1] - gPad;
                        hi = lo + gH[1] + 2 * gPad;
                        double ddy = py < lo ? lo - py : (py > hi ? py - hi : 0);
                        double dxy2 = ddx2 + ddy * ddy;
                        if (dxy2 >= bound2) continue;
                        boolean edge = xEdge || Math.abs(iy - cy) == s;
                        int izStep = (edge || s == 0) ? 1 : 2 * s;
                        for (int iz = cz - s; iz <= cz + s; iz += izStep) {
                            if (iz < 0 || iz >= n2) continue;
                            lo = gMin[2] + iz * gH[2] - gPad;
                            hi = lo + gH[2] + 2 * gPad;
                            double ddz = pz < lo ? lo - pz : (pz > hi ? pz - hi : 0);
                            if (dxy2 + ddz * ddz >= bound2) continue;
                            int c = (ix * n1 + iy) * n2 + iz;
                            for (int j = cellStart[c], jEnd = cellStart[c + 1]; j < jEnd; j++) {
                                double dx = gXYZ[3 * j] - px, dy = gXYZ[3 * j + 1] - py, dz = gXYZ[3 * j + 2] - pz;
                                double r2 = dx * dx + dy * dy + dz * dz;
                                if (r2 < bound2) bound2 = r2;
                            }
                        }
                    }
                }
            }
            if (bound2 < bound2Start) best = Math.sqrt(bound2) - gR;
        }
        return best * best;
    }

    /**
     * Distance to the nearest atom surface (squared) for cubes, using the grid.  A cube's
     * surface distance is between |p-c| - sqrt(3)a and |p-c| - a (a = half the edge length),
     * so atoms with centers farther than best + sqrt(3)a (gR) cannot be nearest.
     */
    protected double findNearestPointGridCube(Vector position) {
        if (gridStale) buildGrid();
        double px = position.getX(0), py = position.getX(1), pz = position.getX(2);
        double best2 = Double.POSITIVE_INFINITY;   // squared distance; sqrt is only taken when the bound shrinks
        for (int i = 0; i < nDirect; i++) {
            double a = dirR[i];
            double dx = Math.max(Math.abs(dirXYZ[3 * i] - px) - a, 0);
            double dy = Math.max(Math.abs(dirXYZ[3 * i + 1] - py) - a, 0);
            double dz = Math.max(Math.abs(dirXYZ[3 * i + 2] - pz) - a, 0);
            double d2 = dx * dx + dy * dy + dz * dz;
            if (d2 < best2) best2 = d2;
        }
        if (nGrid > 0) {
            double a = gHalf;
            double bound = Math.sqrt(best2) + gR;
            double bound2 = bound * bound;
            int cx = cellCoord(px, 0), cy = cellCoord(py, 1), cz = cellCoord(pz, 2);
            int n0 = gNc[0], n1 = gNc[1], n2 = gNc[2];
            int sMax = Math.max(n0, Math.max(n1, n2));
            for (int s = 0; s < sMax; s++) {
                if (s > 1) {
                    double lb = (s - 1) * gMinH - gPad;
                    if (lb > 0 && lb * lb >= bound2) break;
                }
                int ixLo = Math.max(cx - s, 0), ixHi = Math.min(cx + s, n0 - 1);
                int iyLo = Math.max(cy - s, 0), iyHi = Math.min(cy + s, n1 - 1);
                for (int ix = ixLo; ix <= ixHi; ix++) {
                    double lo = gMin[0] + ix * gH[0] - gPad;
                    double hi = lo + gH[0] + 2 * gPad;
                    double ddx = px < lo ? lo - px : (px > hi ? px - hi : 0);
                    double ddx2 = ddx * ddx;
                    if (ddx2 >= bound2) continue;
                    boolean xEdge = Math.abs(ix - cx) == s;
                    for (int iy = iyLo; iy <= iyHi; iy++) {
                        lo = gMin[1] + iy * gH[1] - gPad;
                        hi = lo + gH[1] + 2 * gPad;
                        double ddy = py < lo ? lo - py : (py > hi ? py - hi : 0);
                        double dxy2 = ddx2 + ddy * ddy;
                        if (dxy2 >= bound2) continue;
                        boolean edge = xEdge || Math.abs(iy - cy) == s;
                        int izStep = (edge || s == 0) ? 1 : 2 * s;
                        for (int iz = cz - s; iz <= cz + s; iz += izStep) {
                            if (iz < 0 || iz >= n2) continue;
                            lo = gMin[2] + iz * gH[2] - gPad;
                            hi = lo + gH[2] + 2 * gPad;
                            double ddz = pz < lo ? lo - pz : (pz > hi ? pz - hi : 0);
                            if (dxy2 + ddz * ddz >= bound2) continue;
                            int c = (ix * n1 + iy) * n2 + iz;
                            for (int j = cellStart[c], jEnd = cellStart[c + 1]; j < jEnd; j++) {
                                double dx = Math.max(Math.abs(gXYZ[3 * j] - px) - a, 0);
                                double dy = Math.max(Math.abs(gXYZ[3 * j + 1] - py) - a, 0);
                                double dz = Math.max(Math.abs(gXYZ[3 * j + 2] - pz) - a, 0);
                                double d2 = dx * dx + dy * dy + dz * dz;
                                if (d2 < best2) {
                                    best2 = d2;
                                    bound = Math.sqrt(d2) + gR;
                                    bound2 = bound * bound;
                                }
                            }
                        }
                    }
                }
            }
        }
        return best2;
    }

    public double findNearestPoint(Vector position) {
        if (!useGrid) return findNearestPointAll(position);
        double d2 = shape == Shape.CUBE ? findNearestPointGridCube(position) : findNearestPointGrid(position);
        if (debugCount > 0) {
            debugCount--;
            double d2All = findNearestPointAll(position);
            if (Math.abs(Math.sqrt(d2) - Math.sqrt(d2All)) > debugTolerance * (1 + Math.sqrt(d2All))) {
                throw new RuntimeException("grid search gave distance " + Math.sqrt(d2) + " but full loop gave " + Math.sqrt(d2All) + " at " + position);
            }
        }
        return d2;
    }

    /** Distance to the nearest atom surface (squared), looping over all atoms. */
    public double findNearestPointAll(Vector position) {
        IAtomList atoms = this.box.getLeafList();
        double minDistance = Double.POSITIVE_INFINITY;

        Vector rMin = box.getSpace().makeVector();
        Vector rMax = box.getSpace().makeVector();
        for(IAtom a : atoms) {
            double sigma = this.sigmaByType[a.getType().getIndex()];
            double distance;
            if (shape == Shape.SPHERE) {
                double r2 = a.getPosition().Mv1Squared(position);
                distance = Math.sqrt(r2) - sigma * 0.5;
            }
            else if (shape == Shape.CUBE) {
                Vector r = a.getPosition();
                rMax.E(r);
                rMax.PE(0.5*sigma);
                rMin.E(r);
                rMin.PE(-0.5*sigma);
                double r2 = 0;
                for (int i=0; i<3; i++) {
                    double dx = Math.max(rMin.getX(i) - position.getX(i), position.getX(i) - rMax.getX(i));
                    dx = Math.max(dx, 0);
                    r2 += dx*dx;
                }
                distance = Math.sqrt(r2);
            }
            else {
                throw new RuntimeException("I don't know how to handle shape "+shape);
            }
            minDistance = Math.min(distance, minDistance);
        }

        return minDistance * minDistance;
    }

    public WalkResult walk() {
        WalkResult result = new WalkResult();
        Vector3D position = new Vector3D();
        // start on the launch sphere
        position.setRandomSphere(this.random);
        position.TE(this.boundingSphereRadius);
        position.PE(this.boundingSphereCenter);
        result.startPoint.E(position);

        while(true) {
            // take a step of size that is small enough that we can't walk through
            // our object
            double minDistanceSqr = this.findNearestPoint(position);
//            System.out.println("minDistnaceSqr "+minDistanceSqr);
            double minDistance = Math.sqrt(minDistanceSqr);
            if (minDistance <= this.shellThickness) {
                // we are so close to the object that we just assume that we hit
                result.endPoint.E(position);
                result.hitObject = true;
                return result;
            }

            ++result.numSteps;
            Vector3D step = new Vector3D();
            step.setRandomSphere(this.random);
            step.TE(minDistance);
            position.PE(step);
            double centerDistSqr = position.Mv1Squared(this.boundingSphereCenter);
            if (centerDistSqr > this.boundingSphereRadius * this.boundingSphereRadius) {
                // we have left the bounding sphere
                double alpha = this.boundingSphereRadius / Math.sqrt(centerDistSqr);
                if (this.random.nextDouble() < 1.0 - alpha) {
                    // and we will escape to infinity
                    result.hitObject = false;
                    return result;
                }

                // we return to the bounding sphere and contact the surface at some point
                // the return point we choose is random, but biased;
                //    it's more likely to be near our current out-of-sphere point
                position = BiasedSpherePointDirect.generate(this.random, this.boundingSphereCenter, this.boundingSphereRadius, position, alpha);
            }
        }
    }

    public static class WalkResult {
        public boolean hitObject;
        public int numSteps;
        public Vector3D startPoint = new Vector3D();
        public Vector3D endPoint = new Vector3D();
    }

    public enum Shape {
        SPHERE, CUBE
    }
}

