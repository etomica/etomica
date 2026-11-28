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

public class WalkerExterior {
    protected final IRandom random;
    protected final Box box;
    protected final double[] sigmaByType;
    public double boundingSphereRadius;
    public Vector boundingSphereCenter;
    protected double shellThickness;
    protected Shape shape = Shape.SPHERE;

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
    }

    public double findNearestPoint(Vector position) {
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

