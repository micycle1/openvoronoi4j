// GENERATED FILE - DO NOT EDIT.
package com.github.micycle1.openvoronoi4j.internal.numeric;

import com.github.micycle1.robustpredicates.ExpansionArithmetic;

/**
 * Adaptive exact geometric predicates: each public method runs a fast
 * floating-point filter with a derived error bound (stage A), an
 * exact-difference expansion stage (stage B) and an exact
 * expansion-arithmetic fallback (stage D), so the returned sign is always
 * the exact sign of the predicate, provided no intermediate product over-
 * or underflows (the same domain restriction as Shewchuk's original
 * routines).
 *
 * <p>The documented 2D conventions assume the usual mathematical
 * orientation with the y axis pointing up; with a downward y axis (screen
 * coordinates) the geometric reading of the signs flips (counterclockwise
 * reads as clockwise, left as right).
 */
public final class VoronoiPredicates {

    /** Internal sentinel: a filter stage could not certify the sign. */
    public static final int SIGN_UNCERTAIN = -2;

    private VoronoiPredicates() {
    }

    /** Zero for parallel directions AB and CD. */
    public static int parallel2d(double ax, double ay, double bx, double by, double cx, double cy, double dx, double dy) {
        int s = parallel2dStageA(ax, ay, bx, by, cx, cy, dx, dy);
        if (s != SIGN_UNCERTAIN) {
            return s;
        }
        s = parallel2dStageB(ax, ay, bx, by, cx, cy, dx, dy);
        if (s != SIGN_UNCERTAIN) {
            return s;
        }
        return parallel2dStageD(ax, ay, bx, by, cx, cy, dx, dy);
    }

    static int parallel2dStageA(double ax, double ay, double bx, double by, double cx, double cy, double dx, double dy) {
        final double v2 = bx - ax;
        final double v5 = dy - cy;
        final double v6 = v2 * v5;
        final double v9 = by - ay;
        final double v12 = dx - cx;
        final double v13 = v9 * v12;
        final double v14 = v6 - v13;
        final double v16 = Math.abs(v6);
        final double v17 = Math.abs(v13);
        final double v18 = v16 + v17;
        final double v20 = v18 + 0x1.0p-1021;
        final double v21 = 0x1.7fffffe95f621p-52 * v20;
        if (v14 > v21) {
            return 1;
        }
        if (v14 < -v21) {
            return -1;
        }
        if (v21 == 0.0 && v14 == 0.0) {
            return 0;
        }
        return SIGN_UNCERTAIN;
    }

    static int parallel2dStageB(double ax, double ay, double bx, double by, double cx, double cy, double dx, double dy) {
        final double[] buf = new double[12];
        final double d0 = bx - ax;
        if (ExpansionArithmetic.twoDiffTail(bx, ax, d0) != 0.0) {
            return SIGN_UNCERTAIN;
        }
        buf[0] = d0;
        final double d1 = dy - cy;
        if (ExpansionArithmetic.twoDiffTail(dy, cy, d1) != 0.0) {
            return SIGN_UNCERTAIN;
        }
        buf[1] = d1;
        final double d3 = by - ay;
        if (ExpansionArithmetic.twoDiffTail(by, ay, d3) != 0.0) {
            return SIGN_UNCERTAIN;
        }
        buf[4] = d3;
        final double d4 = dx - cx;
        if (ExpansionArithmetic.twoDiffTail(dx, cx, d4) != 0.0) {
            return SIGN_UNCERTAIN;
        }
        buf[5] = d4;
        final int e2 = ExpansionArithmetic.expansionTimes(buf, 0, 1, buf, 1, 2, buf, 2, false);
        final int e5 = ExpansionArithmetic.expansionTimes(buf, 4, 5, buf, 5, 6, buf, 6, false);
        final int e6 = ExpansionArithmetic.expansionSum(buf, 2, e2, buf, 6, e5, buf, 8, false, true, false);
        return ExpansionArithmetic.signOf(buf, 8, e6);
    }

    static int parallel2dStageD(double ax, double ay, double bx, double by, double cx, double cy, double dx, double dy) {
        final double[] buf = new double[40];
        final int e0 = ExpansionArithmetic.twoDiff(bx, ax, buf, 0, false);
        final int e1 = ExpansionArithmetic.twoDiff(dy, cy, buf, 2, false);
        final int e2 = ExpansionArithmetic.expansionTimes(buf, 0, e0, buf, 2, e1, buf, 4, false);
        final int e3 = ExpansionArithmetic.twoDiff(by, ay, buf, 12, false);
        final int e4 = ExpansionArithmetic.twoDiff(dx, cx, buf, 14, false);
        final int e5 = ExpansionArithmetic.expansionTimes(buf, 12, e3, buf, 14, e4, buf, 16, false);
        final int e6 = ExpansionArithmetic.fastExpansionSum(buf, 4, e2, buf, 16, e5, buf, 24, false, true, false);
        return ExpansionArithmetic.signOf(buf, 24, e6);
    }

    /** Sign of AP dot AB. */
    public static int projection2d(double ax, double ay, double bx, double by, double px, double py) {
        int s = projection2dStageA(ax, ay, bx, by, px, py);
        if (s != SIGN_UNCERTAIN) {
            return s;
        }
        s = projection2dStageB(ax, ay, bx, by, px, py);
        if (s != SIGN_UNCERTAIN) {
            return s;
        }
        return projection2dStageD(ax, ay, bx, by, px, py);
    }

    static int projection2dStageA(double ax, double ay, double bx, double by, double px, double py) {
        final double v2 = px - ax;
        final double v4 = bx - ax;
        final double v5 = v2 * v4;
        final double v8 = py - ay;
        final double v10 = by - ay;
        final double v11 = v8 * v10;
        final double v12 = v5 + v11;
        final double v14 = Math.abs(v5);
        final double v15 = Math.abs(v11);
        final double v16 = v14 + v15;
        final double v18 = v16 + 0x1.0p-1021;
        final double v19 = 0x1.7fffffe95f621p-52 * v18;
        if (v12 > v19) {
            return 1;
        }
        if (v12 < -v19) {
            return -1;
        }
        if (v19 == 0.0 && v12 == 0.0) {
            return 0;
        }
        return SIGN_UNCERTAIN;
    }

    static int projection2dStageB(double ax, double ay, double bx, double by, double px, double py) {
        final double[] buf = new double[12];
        final double d0 = px - ax;
        if (ExpansionArithmetic.twoDiffTail(px, ax, d0) != 0.0) {
            return SIGN_UNCERTAIN;
        }
        buf[0] = d0;
        final double d1 = bx - ax;
        if (ExpansionArithmetic.twoDiffTail(bx, ax, d1) != 0.0) {
            return SIGN_UNCERTAIN;
        }
        buf[1] = d1;
        final double d3 = py - ay;
        if (ExpansionArithmetic.twoDiffTail(py, ay, d3) != 0.0) {
            return SIGN_UNCERTAIN;
        }
        buf[4] = d3;
        final double d4 = by - ay;
        if (ExpansionArithmetic.twoDiffTail(by, ay, d4) != 0.0) {
            return SIGN_UNCERTAIN;
        }
        buf[5] = d4;
        final int e2 = ExpansionArithmetic.expansionTimes(buf, 0, 1, buf, 1, 2, buf, 2, false);
        final int e5 = ExpansionArithmetic.expansionTimes(buf, 4, 5, buf, 5, 6, buf, 6, false);
        final int e6 = ExpansionArithmetic.expansionSum(buf, 2, e2, buf, 6, e5, buf, 8, false, false, false);
        return ExpansionArithmetic.signOf(buf, 8, e6);
    }

    static int projection2dStageD(double ax, double ay, double bx, double by, double px, double py) {
        final double[] buf = new double[40];
        final int e0 = ExpansionArithmetic.twoDiff(px, ax, buf, 0, false);
        final int e1 = ExpansionArithmetic.twoDiff(bx, ax, buf, 2, false);
        final int e2 = ExpansionArithmetic.expansionTimes(buf, 0, e0, buf, 2, e1, buf, 4, false);
        final int e3 = ExpansionArithmetic.twoDiff(py, ay, buf, 12, false);
        final int e4 = ExpansionArithmetic.twoDiff(by, ay, buf, 14, false);
        final int e5 = ExpansionArithmetic.expansionTimes(buf, 12, e3, buf, 14, e4, buf, 16, false);
        final int e6 = ExpansionArithmetic.fastExpansionSum(buf, 4, e2, buf, 16, e5, buf, 24, false, false, false);
        return ExpansionArithmetic.signOf(buf, 24, e6);
    }

    /** Negative if P is closer to A than B. */
    public static int comparePointPoint(double px, double py, double ax, double ay, double bx, double by) {
        int s = comparePointPointStageA(px, py, ax, ay, bx, by);
        if (s != SIGN_UNCERTAIN) {
            return s;
        }
        s = comparePointPointStageB(px, py, ax, ay, bx, by);
        if (s != SIGN_UNCERTAIN) {
            return s;
        }
        return comparePointPointStageD(px, py, ax, ay, bx, by);
    }

    static int comparePointPointStageA(double px, double py, double ax, double ay, double bx, double by) {
        final double v2 = px - ax;
        final double v3 = v2 * v2;
        final double v6 = py - ay;
        final double v7 = v6 * v6;
        final double v8 = v3 + v7;
        final double v10 = px - bx;
        final double v11 = v10 * v10;
        final double v13 = py - by;
        final double v14 = v13 * v13;
        final double v15 = v11 + v14;
        final double v16 = v8 - v15;
        final double v18 = Math.abs(v3);
        final double v19 = Math.abs(v7);
        final double v20 = v18 + v19;
        final double v21 = Math.abs(v11);
        final double v22 = Math.abs(v14);
        final double v23 = v21 + v22;
        final double v24 = v20 + v23;
        final double v26 = v24 + 0x1.0p-1020;
        final double v27 = 0x1.ffffffe95f623p-52 * v26;
        if (v16 > v27) {
            return 1;
        }
        if (v16 < -v27) {
            return -1;
        }
        if (v27 == 0.0 && v16 == 0.0) {
            return 0;
        }
        return SIGN_UNCERTAIN;
    }

    static int comparePointPointStageB(double px, double py, double ax, double ay, double bx, double by) {
        final double[] buf = new double[28];
        final double d0 = px - ax;
        if (ExpansionArithmetic.twoDiffTail(px, ax, d0) != 0.0) {
            return SIGN_UNCERTAIN;
        }
        buf[0] = d0;
        final double d2 = py - ay;
        if (ExpansionArithmetic.twoDiffTail(py, ay, d2) != 0.0) {
            return SIGN_UNCERTAIN;
        }
        buf[3] = d2;
        final double d5 = px - bx;
        if (ExpansionArithmetic.twoDiffTail(px, bx, d5) != 0.0) {
            return SIGN_UNCERTAIN;
        }
        buf[10] = d5;
        final double d7 = py - by;
        if (ExpansionArithmetic.twoDiffTail(py, by, d7) != 0.0) {
            return SIGN_UNCERTAIN;
        }
        buf[13] = d7;
        final int e1 = ExpansionArithmetic.expansionTimes(buf, 0, 1, buf, 0, 1, buf, 1, false);
        final int e3 = ExpansionArithmetic.expansionTimes(buf, 3, 4, buf, 3, 4, buf, 4, false);
        final int e4 = ExpansionArithmetic.expansionSum(buf, 1, e1, buf, 4, e3, buf, 6, false, false, false);
        final int e6 = ExpansionArithmetic.expansionTimes(buf, 10, 11, buf, 10, 11, buf, 11, false);
        final int e8 = ExpansionArithmetic.expansionTimes(buf, 13, 14, buf, 13, 14, buf, 14, false);
        final int e9 = ExpansionArithmetic.expansionSum(buf, 11, e6, buf, 14, e8, buf, 16, false, false, false);
        final int e10 = ExpansionArithmetic.fastExpansionSum(buf, 6, e4, buf, 16, e9, buf, 20, false, true, false);
        return ExpansionArithmetic.signOf(buf, 20, e10);
    }

    static int comparePointPointStageD(double px, double py, double ax, double ay, double bx, double by) {
        final double[] buf = new double[80];
        final int e0 = ExpansionArithmetic.twoDiff(px, ax, buf, 0, false);
        final int e1 = ExpansionArithmetic.twoSquare(buf, 0, e0, buf, 2, false);
        final int e2 = ExpansionArithmetic.twoDiff(py, ay, buf, 8, false);
        final int e3 = ExpansionArithmetic.twoSquare(buf, 8, e2, buf, 10, false);
        final int e4 = ExpansionArithmetic.fastExpansionSum(buf, 2, e1, buf, 10, e3, buf, 16, false, false, false);
        final int e5 = ExpansionArithmetic.twoDiff(px, bx, buf, 28, false);
        final int e6 = ExpansionArithmetic.twoSquare(buf, 28, e5, buf, 30, false);
        final int e7 = ExpansionArithmetic.twoDiff(py, by, buf, 36, false);
        final int e8 = ExpansionArithmetic.twoSquare(buf, 36, e7, buf, 38, false);
        final int e9 = ExpansionArithmetic.fastExpansionSum(buf, 30, e6, buf, 38, e8, buf, 44, false, false, false);
        final int e10 = ExpansionArithmetic.fastExpansionSum(buf, 16, e4, buf, 44, e9, buf, 56, false, true, true);
        return ExpansionArithmetic.signOf(buf, 56, e10);
    }

    /** Negative if P is closer to A than line BC. */
    public static int comparePointLine(double px, double py, double ax, double ay, double bx, double by, double cx, double cy) {
        int s = comparePointLineStageA(px, py, ax, ay, bx, by, cx, cy);
        if (s != SIGN_UNCERTAIN) {
            return s;
        }
        s = comparePointLineStageB(px, py, ax, ay, bx, by, cx, cy);
        if (s != SIGN_UNCERTAIN) {
            return s;
        }
        return comparePointLineStageD(px, py, ax, ay, bx, by, cx, cy);
    }

    static int comparePointLineStageA(double px, double py, double ax, double ay, double bx, double by, double cx, double cy) {
        final double v2 = px - ax;
        final double v3 = v2 * v2;
        final double v6 = py - ay;
        final double v7 = v6 * v6;
        final double v8 = v3 + v7;
        final double v11 = cx - bx;
        final double v12 = v11 * v11;
        final double v15 = cy - by;
        final double v16 = v15 * v15;
        final double v17 = v12 + v16;
        final double v18 = v8 * v17;
        final double v19 = py - by;
        final double v20 = v11 * v19;
        final double v21 = px - bx;
        final double v22 = v15 * v21;
        final double v23 = v20 - v22;
        final double v24 = v23 * v23;
        final double v25 = v18 - v24;
        final double v27 = Math.abs(v3);
        final double v28 = Math.abs(v7);
        final double v29 = v27 + v28;
        final double v31 = v29 + 0x1.0p-1021;
        final double v32 = Math.abs(v12);
        final double v33 = Math.abs(v16);
        final double v34 = v32 + v33;
        final double v35 = v34 + 0x1.0p-1021;
        final double v36 = v31 * v35;
        final double v37 = Math.abs(v20);
        final double v38 = Math.abs(v22);
        final double v39 = v37 + v38;
        final double v40 = v39 + 0x1.0p-1021;
        final double v41 = v40 * v40;
        final double v42 = v36 + v41;
        final double v43 = v42 + 0x1.0p-1021;
        final double v44 = 0x1.1ffffff4afb14p-50 * v43;
        if (v25 > v44) {
            return 1;
        }
        if (v25 < -v44) {
            return -1;
        }
        if (v44 == 0.0 && v25 == 0.0) {
            return 0;
        }
        return SIGN_UNCERTAIN;
    }

    static int comparePointLineStageB(double px, double py, double ax, double ay, double bx, double by, double cx, double cy) {
        final double[] buf = new double[158];
        final double d0 = px - ax;
        if (ExpansionArithmetic.twoDiffTail(px, ax, d0) != 0.0) {
            return SIGN_UNCERTAIN;
        }
        buf[0] = d0;
        final double d2 = py - ay;
        if (ExpansionArithmetic.twoDiffTail(py, ay, d2) != 0.0) {
            return SIGN_UNCERTAIN;
        }
        buf[3] = d2;
        final double d5 = cx - bx;
        if (ExpansionArithmetic.twoDiffTail(cx, bx, d5) != 0.0) {
            return SIGN_UNCERTAIN;
        }
        buf[10] = d5;
        final double d7 = cy - by;
        if (ExpansionArithmetic.twoDiffTail(cy, by, d7) != 0.0) {
            return SIGN_UNCERTAIN;
        }
        buf[13] = d7;
        final double d11 = py - by;
        if (ExpansionArithmetic.twoDiffTail(py, by, d11) != 0.0) {
            return SIGN_UNCERTAIN;
        }
        buf[52] = d11;
        final double d13 = px - bx;
        if (ExpansionArithmetic.twoDiffTail(px, bx, d13) != 0.0) {
            return SIGN_UNCERTAIN;
        }
        buf[55] = d13;
        final int e1 = ExpansionArithmetic.expansionTimes(buf, 0, 1, buf, 0, 1, buf, 1, false);
        final int e3 = ExpansionArithmetic.expansionTimes(buf, 3, 4, buf, 3, 4, buf, 4, false);
        final int e4 = ExpansionArithmetic.expansionSum(buf, 1, e1, buf, 4, e3, buf, 6, false, false, false);
        final int e6 = ExpansionArithmetic.expansionTimes(buf, 10, 11, buf, 10, 11, buf, 11, false);
        final int e8 = ExpansionArithmetic.expansionTimes(buf, 13, 14, buf, 13, 14, buf, 14, false);
        final int e9 = ExpansionArithmetic.expansionSum(buf, 11, e6, buf, 14, e8, buf, 16, false, false, false);
        final int e10 = ExpansionArithmetic.expansionTimes(buf, 6, e4, buf, 16, e9, buf, 20, true);
        final int e12 = ExpansionArithmetic.expansionTimes(buf, 10, 11, buf, 52, 53, buf, 53, false);
        final int e14 = ExpansionArithmetic.expansionTimes(buf, 13, 14, buf, 55, 56, buf, 56, false);
        final int e15 = ExpansionArithmetic.expansionSum(buf, 53, e12, buf, 56, e14, buf, 58, false, true, false);
        final int e16 = ExpansionArithmetic.expansionTimes(buf, 58, e15, buf, 58, e15, buf, 62, true);
        final int e17 = ExpansionArithmetic.fastExpansionSum(buf, 20, e10, buf, 62, e16, buf, 94, false, true, true);
        return ExpansionArithmetic.signOf(buf, 94, e17);
    }

    static int comparePointLineStageD(double px, double py, double ax, double ay, double bx, double by, double cx, double cy) {
        final double[] buf = new double[1692];
        final int e0 = ExpansionArithmetic.twoDiff(px, ax, buf, 0, false);
        final int e1 = ExpansionArithmetic.twoSquare(buf, 0, e0, buf, 2, false);
        final int e2 = ExpansionArithmetic.twoDiff(py, ay, buf, 8, false);
        final int e3 = ExpansionArithmetic.twoSquare(buf, 8, e2, buf, 10, false);
        final int e4 = ExpansionArithmetic.fastExpansionSum(buf, 2, e1, buf, 10, e3, buf, 16, false, false, false);
        final int e5 = ExpansionArithmetic.twoDiff(cx, bx, buf, 28, false);
        final int e6 = ExpansionArithmetic.twoSquare(buf, 28, e5, buf, 30, false);
        final int e7 = ExpansionArithmetic.twoDiff(cy, by, buf, 36, false);
        final int e8 = ExpansionArithmetic.twoSquare(buf, 36, e7, buf, 38, false);
        final int e9 = ExpansionArithmetic.fastExpansionSum(buf, 30, e6, buf, 38, e8, buf, 44, false, false, false);
        final int e10 = ExpansionArithmetic.expansionTimes(buf, 16, e4, buf, 44, e9, buf, 56, true);
        final int e11 = ExpansionArithmetic.twoDiff(py, by, buf, 344, false);
        final int e12 = ExpansionArithmetic.expansionTimes(buf, 28, e5, buf, 344, e11, buf, 346, false);
        final int e13 = ExpansionArithmetic.twoDiff(px, bx, buf, 354, false);
        final int e14 = ExpansionArithmetic.expansionTimes(buf, 36, e7, buf, 354, e13, buf, 356, false);
        final int e15 = ExpansionArithmetic.fastExpansionSum(buf, 346, e12, buf, 356, e14, buf, 364, false, true, false);
        final int e16 = ExpansionArithmetic.expansionTimes(buf, 364, e15, buf, 364, e15, buf, 380, true);
        final int e17 = ExpansionArithmetic.fastExpansionSum(buf, 56, e10, buf, 380, e16, buf, 892, false, true, true);
        return ExpansionArithmetic.signOf(buf, 892, e17);
    }

    /** Negative if P is closer to line AB than line CD. */
    public static int compareLineLine(double px, double py, double ax, double ay, double bx, double by, double cx, double cy, double dx, double dy) {
        int s = compareLineLineStageA(px, py, ax, ay, bx, by, cx, cy, dx, dy);
        if (s != SIGN_UNCERTAIN) {
            return s;
        }
        s = compareLineLineStageB(px, py, ax, ay, bx, by, cx, cy, dx, dy);
        if (s != SIGN_UNCERTAIN) {
            return s;
        }
        return compareLineLineStageD(px, py, ax, ay, bx, by, cx, cy, dx, dy);
    }

    static int compareLineLineStageA(double px, double py, double ax, double ay, double bx, double by, double cx, double cy, double dx, double dy) {
        final double v2 = bx - ax;
        final double v5 = py - ay;
        final double v6 = v2 * v5;
        final double v8 = by - ay;
        final double v10 = px - ax;
        final double v11 = v8 * v10;
        final double v12 = v6 - v11;
        final double v13 = v12 * v12;
        final double v16 = dx - cx;
        final double v17 = v16 * v16;
        final double v20 = dy - cy;
        final double v21 = v20 * v20;
        final double v22 = v17 + v21;
        final double v23 = v13 * v22;
        final double v24 = py - cy;
        final double v25 = v16 * v24;
        final double v26 = px - cx;
        final double v27 = v20 * v26;
        final double v28 = v25 - v27;
        final double v29 = v28 * v28;
        final double v30 = v2 * v2;
        final double v31 = v8 * v8;
        final double v32 = v30 + v31;
        final double v33 = v29 * v32;
        final double v34 = v23 - v33;
        final double v36 = Math.abs(v6);
        final double v37 = Math.abs(v11);
        final double v38 = v36 + v37;
        final double v40 = v38 + 0x1.0p-1021;
        final double v41 = v40 * v40;
        final double v43 = v41 + 0x1.0p-1022;
        final double v44 = Math.abs(v17);
        final double v45 = Math.abs(v21);
        final double v46 = v44 + v45;
        final double v47 = v46 + 0x1.0p-1021;
        final double v48 = v43 * v47;
        final double v49 = Math.abs(v25);
        final double v50 = Math.abs(v27);
        final double v51 = v49 + v50;
        final double v52 = v51 + 0x1.0p-1021;
        final double v53 = v52 * v52;
        final double v54 = v53 + 0x1.0p-1022;
        final double v55 = Math.abs(v30);
        final double v56 = Math.abs(v31);
        final double v57 = v55 + v56;
        final double v58 = v57 + 0x1.0p-1021;
        final double v59 = v54 * v58;
        final double v60 = v48 + v59;
        final double v61 = v60 + 0x1.0p-1021;
        final double v62 = 0x1.bfffffef0789fp-50 * v61;
        if (v34 > v62) {
            return 1;
        }
        if (v34 < -v62) {
            return -1;
        }
        if (v62 == 0.0 && v34 == 0.0) {
            return 0;
        }
        return SIGN_UNCERTAIN;
    }

    static int compareLineLineStageB(double px, double py, double ax, double ay, double bx, double by, double cx, double cy, double dx, double dy) {
        final double[] buf = new double[1128];
        final double d0 = bx - ax;
        if (ExpansionArithmetic.twoDiffTail(bx, ax, d0) != 0.0) {
            return SIGN_UNCERTAIN;
        }
        buf[0] = d0;
        final double d1 = py - ay;
        if (ExpansionArithmetic.twoDiffTail(py, ay, d1) != 0.0) {
            return SIGN_UNCERTAIN;
        }
        buf[1] = d1;
        final double d3 = by - ay;
        if (ExpansionArithmetic.twoDiffTail(by, ay, d3) != 0.0) {
            return SIGN_UNCERTAIN;
        }
        buf[4] = d3;
        final double d4 = px - ax;
        if (ExpansionArithmetic.twoDiffTail(px, ax, d4) != 0.0) {
            return SIGN_UNCERTAIN;
        }
        buf[5] = d4;
        final double d8 = dx - cx;
        if (ExpansionArithmetic.twoDiffTail(dx, cx, d8) != 0.0) {
            return SIGN_UNCERTAIN;
        }
        buf[44] = d8;
        final double d10 = dy - cy;
        if (ExpansionArithmetic.twoDiffTail(dy, cy, d10) != 0.0) {
            return SIGN_UNCERTAIN;
        }
        buf[47] = d10;
        final double d14 = py - cy;
        if (ExpansionArithmetic.twoDiffTail(py, cy, d14) != 0.0) {
            return SIGN_UNCERTAIN;
        }
        buf[310] = d14;
        final double d16 = px - cx;
        if (ExpansionArithmetic.twoDiffTail(px, cx, d16) != 0.0) {
            return SIGN_UNCERTAIN;
        }
        buf[313] = d16;
        final int e2 = ExpansionArithmetic.expansionTimes(buf, 0, 1, buf, 1, 2, buf, 2, false);
        final int e5 = ExpansionArithmetic.expansionTimes(buf, 4, 5, buf, 5, 6, buf, 6, false);
        final int e6 = ExpansionArithmetic.expansionSum(buf, 2, e2, buf, 6, e5, buf, 8, false, true, false);
        final int e7 = ExpansionArithmetic.expansionTimes(buf, 8, e6, buf, 8, e6, buf, 12, true);
        final int e9 = ExpansionArithmetic.expansionTimes(buf, 44, 45, buf, 44, 45, buf, 45, false);
        final int e11 = ExpansionArithmetic.expansionTimes(buf, 47, 48, buf, 47, 48, buf, 48, false);
        final int e12 = ExpansionArithmetic.expansionSum(buf, 45, e9, buf, 48, e11, buf, 50, false, false, false);
        final int e13 = ExpansionArithmetic.expansionTimes(buf, 12, e7, buf, 50, e12, buf, 54, true);
        final int e15 = ExpansionArithmetic.expansionTimes(buf, 44, 45, buf, 310, 311, buf, 311, false);
        final int e17 = ExpansionArithmetic.expansionTimes(buf, 47, 48, buf, 313, 314, buf, 314, false);
        final int e18 = ExpansionArithmetic.expansionSum(buf, 311, e15, buf, 314, e17, buf, 316, false, true, false);
        final int e19 = ExpansionArithmetic.expansionTimes(buf, 316, e18, buf, 316, e18, buf, 320, true);
        final int e20 = ExpansionArithmetic.expansionTimes(buf, 0, 1, buf, 0, 1, buf, 352, false);
        final int e21 = ExpansionArithmetic.expansionTimes(buf, 4, 5, buf, 4, 5, buf, 354, false);
        final int e22 = ExpansionArithmetic.expansionSum(buf, 352, e20, buf, 354, e21, buf, 356, false, false, false);
        final int e23 = ExpansionArithmetic.expansionTimes(buf, 320, e19, buf, 356, e22, buf, 360, true);
        final int e24 = ExpansionArithmetic.fastExpansionSum(buf, 54, e13, buf, 360, e23, buf, 616, false, true, true);
        return ExpansionArithmetic.signOf(buf, 616, e24);
    }

    static int compareLineLineStageD(double px, double py, double ax, double ay, double bx, double by, double cx, double cy, double dx, double dy) {
        final double[] buf = new double[50304];
        final int e0 = ExpansionArithmetic.twoDiff(bx, ax, buf, 0, false);
        final int e1 = ExpansionArithmetic.twoDiff(py, ay, buf, 2, false);
        final int e2 = ExpansionArithmetic.expansionTimes(buf, 0, e0, buf, 2, e1, buf, 4, false);
        final int e3 = ExpansionArithmetic.twoDiff(by, ay, buf, 12, false);
        final int e4 = ExpansionArithmetic.twoDiff(px, ax, buf, 14, false);
        final int e5 = ExpansionArithmetic.expansionTimes(buf, 12, e3, buf, 14, e4, buf, 16, false);
        final int e6 = ExpansionArithmetic.fastExpansionSum(buf, 4, e2, buf, 16, e5, buf, 24, false, true, false);
        final int e7 = ExpansionArithmetic.expansionTimes(buf, 24, e6, buf, 24, e6, buf, 40, true);
        final int e8 = ExpansionArithmetic.twoDiff(dx, cx, buf, 552, false);
        final int e9 = ExpansionArithmetic.twoSquare(buf, 552, e8, buf, 554, false);
        final int e10 = ExpansionArithmetic.twoDiff(dy, cy, buf, 560, false);
        final int e11 = ExpansionArithmetic.twoSquare(buf, 560, e10, buf, 562, false);
        final int e12 = ExpansionArithmetic.fastExpansionSum(buf, 554, e9, buf, 562, e11, buf, 568, false, false, false);
        final int e13 = ExpansionArithmetic.expansionTimes(buf, 40, e7, buf, 568, e12, buf, 580, true);
        final int e14 = ExpansionArithmetic.twoDiff(py, cy, buf, 12868, false);
        final int e15 = ExpansionArithmetic.expansionTimes(buf, 552, e8, buf, 12868, e14, buf, 12870, false);
        final int e16 = ExpansionArithmetic.twoDiff(px, cx, buf, 12878, false);
        final int e17 = ExpansionArithmetic.expansionTimes(buf, 560, e10, buf, 12878, e16, buf, 12880, false);
        final int e18 = ExpansionArithmetic.fastExpansionSum(buf, 12870, e15, buf, 12880, e17, buf, 12888, false, true, false);
        final int e19 = ExpansionArithmetic.expansionTimes(buf, 12888, e18, buf, 12888, e18, buf, 12904, true);
        final int e20 = ExpansionArithmetic.twoSquare(buf, 0, e0, buf, 13416, false);
        final int e21 = ExpansionArithmetic.twoSquare(buf, 12, e3, buf, 13422, false);
        final int e22 = ExpansionArithmetic.fastExpansionSum(buf, 13416, e20, buf, 13422, e21, buf, 13428, false, false, false);
        final int e23 = ExpansionArithmetic.expansionTimes(buf, 12904, e19, buf, 13428, e22, buf, 13440, true);
        final int e24 = ExpansionArithmetic.fastExpansionSum(buf, 580, e13, buf, 13440, e23, buf, 25728, false, true, true);
        return ExpansionArithmetic.signOf(buf, 25728, e24);
    }

    /** Polynomial sign for compareCurvature. */
    private static int compareCurvature$sign3(double x0, double x1, double x2, double x3) {
        int s = compareCurvature$sign3StageA(x0, x1, x2, x3);
        if (s != SIGN_UNCERTAIN) {
            return s;
        }
        s = compareCurvature$sign3StageB(x0, x1, x2, x3);
        if (s != SIGN_UNCERTAIN) {
            return s;
        }
        return compareCurvature$sign3StageD(x0, x1, x2, x3);
    }

    static int compareCurvature$sign3StageA(double x0, double x1, double x2, double x3) {
        final double v1 = x0 * x0;
        final double v3 = x3 * x3;
        final double v4 = v3 * x3;
        final double v5 = v1 * v4;
        final double v8 = 0x0.0p0 - x2;
        final double v9 = v8 * v8;
        final double v11 = x1 * x1;
        final double v12 = v11 * x1;
        final double v13 = v9 * v12;
        final double v14 = v5 - v13;
        final double v16 = Math.abs(v1);
        final double v18 = v16 + 0x1.0p-1022;
        final double v19 = Math.abs(v3);
        final double v20 = v19 + 0x1.0p-1022;
        final double v21 = Math.abs(x3);
        final double v22 = v20 * v21;
        final double v23 = v22 + 0x1.0p-1022;
        final double v24 = v18 * v23;
        final double v25 = Math.abs(v9);
        final double v26 = v25 + 0x1.0p-1022;
        final double v27 = Math.abs(v11);
        final double v28 = v27 + 0x1.0p-1022;
        final double v29 = Math.abs(x1);
        final double v30 = v28 * v29;
        final double v31 = v30 + 0x1.0p-1022;
        final double v32 = v26 * v31;
        final double v33 = v24 + v32;
        final double v35 = v33 + 0x1.0p-1021;
        final double v36 = 0x1.7ffffff4afb14p-51 * v35;
        if (v14 > v36) {
            return 1;
        }
        if (v14 < -v36) {
            return -1;
        }
        if (v36 == 0.0 && v14 == 0.0) {
            return 0;
        }
        return SIGN_UNCERTAIN;
    }

    static int compareCurvature$sign3StageB(double x0, double x1, double x2, double x3) {
        final double[] buf = new double[81];
        final double d4 = 0x0.0p0 - x2;
        if (ExpansionArithmetic.twoDiffTail(0x0.0p0, x2, d4) != 0.0) {
            return SIGN_UNCERTAIN;
        }
        buf[24] = d4;
        final int e0 = ExpansionArithmetic.twoProduct(x0, x0, buf, 0, false);
        final int e1 = ExpansionArithmetic.twoProduct(x3, x3, buf, 2, false);
        final int e2 = ExpansionArithmetic.scaleExpansion(buf, 2, e1, x3, buf, 4, false);
        final int e3 = ExpansionArithmetic.expansionTimes(buf, 0, e0, buf, 4, e2, buf, 8, false);
        final int e5 = ExpansionArithmetic.expansionTimes(buf, 24, 25, buf, 24, 25, buf, 25, false);
        final int e6 = ExpansionArithmetic.twoProduct(x1, x1, buf, 27, false);
        final int e7 = ExpansionArithmetic.scaleExpansion(buf, 27, e6, x1, buf, 29, false);
        final int e8 = ExpansionArithmetic.expansionTimes(buf, 25, e5, buf, 29, e7, buf, 33, false);
        final int e9 = ExpansionArithmetic.fastExpansionSum(buf, 8, e3, buf, 33, e8, buf, 49, false, true, true);
        return ExpansionArithmetic.signOf(buf, 49, e9);
    }

    static int compareCurvature$sign3StageD(double x0, double x1, double x2, double x3) {
        final double[] buf = new double[150];
        final int e0 = ExpansionArithmetic.twoProduct(x0, x0, buf, 0, false);
        final int e1 = ExpansionArithmetic.twoProduct(x3, x3, buf, 2, false);
        final int e2 = ExpansionArithmetic.scaleExpansion(buf, 2, e1, x3, buf, 4, false);
        final int e3 = ExpansionArithmetic.expansionTimes(buf, 0, e0, buf, 4, e2, buf, 8, false);
        final int e4 = ExpansionArithmetic.twoDiff(0x0.0p0, x2, buf, 24, false);
        final int e5 = ExpansionArithmetic.twoSquare(buf, 24, e4, buf, 26, false);
        final int e6 = ExpansionArithmetic.twoProduct(x1, x1, buf, 32, false);
        final int e7 = ExpansionArithmetic.scaleExpansion(buf, 32, e6, x1, buf, 34, false);
        final int e8 = ExpansionArithmetic.expansionTimes(buf, 26, e5, buf, 34, e7, buf, 38, true);
        final int e9 = ExpansionArithmetic.fastExpansionSum(buf, 8, e3, buf, 38, e8, buf, 86, false, true, true);
        return ExpansionArithmetic.signOf(buf, 86, e9);
    }

    private static int compareCurvature$sign0(double x0, double x1, double x2, double x3) {
        int a = (((int) Math.signum(x0)) * (1 * ((((int) Math.signum(x3)) * ((int) Math.signum(x3))) * ((int) Math.signum(x3)))));
        int b = (-(((int) Math.signum(x2))));
        if (b == 0 || ((((int) Math.signum(x1)) * ((int) Math.signum(x1))) * ((int) Math.signum(x1))) == 0) return a;
        if (a == 0 || a == b) return b;
        return a * compareCurvature$sign3(x0, x1, x2, x3);
    }

    /** Compare signed curvatures given cross products and positive squared speeds. */
    public static int compareCurvature(double x0, double x1, double x2, double x3) {
        if (((((int) Math.signum(x3)) * ((int) Math.signum(x3))) * ((int) Math.signum(x3))) < 0) throw new ArithmeticException("Negative radicand");
        if (((((int) Math.signum(x1)) * ((int) Math.signum(x1))) * ((int) Math.signum(x1))) < 0) throw new ArithmeticException("Negative radicand");
        return compareCurvature$sign0(x0, x1, x2, x3);
    }
}
