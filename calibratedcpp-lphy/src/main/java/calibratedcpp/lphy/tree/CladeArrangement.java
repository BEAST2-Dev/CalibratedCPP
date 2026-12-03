package calibratedcpp.lphy.tree;

import org.apache.commons.math3.random.RandomGenerator;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.List;

/**
 * Left-to-right arrangement of k calibrated clades and m free lineages along a coalescent point
 * process and, when conditioning on the root age, the boundary at which the root sits.
 *
 * <p>Write p_i = 1 - Q(x_i)/Q(t) for the probability that a node age exceeds the age x_i of clade i
 * given that it is below the conditioning age t, and p = 1 for a free lineage. Every boundary between
 * neighbours a, b must be older than both, so an arrangement has weight prod min(p_a, p_b) over its
 * boundaries; placing the root at a boundary replaces that boundary's factor by 1. {@link #sample}
 * draws exactly from this law (the summands of Xi and Phi in the Calibrated CPP density).
 *
 * <p>Clades are inserted from youngest to oldest, so each boundary's factor is the p of whichever
 * neighbour is inserted last. The total weight then depends on the past only through the number c of
 * contiguous runs ("components") built so far. With f_i(c) the total weight after i clades,
 * <pre>
 *   f_i(c) = c f_{i-1}(c-1)  +  2c p_i f_{i-1}(c)  +  c p_i^2 f_{i-1}(c+1)
 *            (new component)    (extend an end)       (join two neighbours)
 * </pre>
 * and f_0(c) = C(m-1, c-1). The root adds a flag recording whether it has been placed. The steps are
 * drawn backwards from a single component and then replayed forwards; the cost is O(k^2 + m).
 * {@link #logTotalWeight} returns log Xi or log Phi itself in O(k^2).
 *
 * <p>{@code calibratedcpp.CladeArrangement} in the BEAST module is a copy using BEAST's RNG; keep them in step.
 */
public final class CladeArrangement {

    /** Marks a free lineage in {@link #slots}. */
    public static final int FREE = -1;

    /** Stands in for log p when sampling with p = 0, i.e. the node-age CDF has saturated. */
    private static final double MIN_LOG_P = Math.log(Double.MIN_VALUE);

    private static final int NEW = 0, EXTEND = 1, EXTEND_ROOT = 2, JOIN = 3, JOIN_ROOT = 4;

    /** For each slot from left to right, the index of the clade in it or {@link #FREE}. */
    public final int[] slots;

    /** The root lies between slots rootBoundary-1 and rootBoundary; 0 if not conditioned on the root. */
    public final int rootBoundary;

    private CladeArrangement(int[] slots, int rootBoundary) {
        this.slots = slots;
        this.rootBoundary = rootBoundary;
    }

    /**
     * @param logP            log p_i for each clade
     * @param m               number of free lineages
     * @param rootConditioned whether one of the boundaries is the root
     */
    public static CladeArrangement sample(double[] logP, int m, boolean rootConditioned, RandomGenerator random) {
        int k = logP.length;
        if (k + m < (rootConditioned ? 2 : 1)) {
            throw new IllegalArgumentException("Too few lineages to arrange: " + k + " clades, " + m + " free.");
        }

        Integer[] order = youngestFirst(logP);
        double[] lp = sorted(logP, order);
        Arrays.setAll(lp, i -> lp[i] == Double.NEGATIVE_INFINITY ? MIN_LOG_P : lp[i]);
        double[][][] f = weights(lp, m, rootConditioned);

        // backwards: which step led to each state, starting from one component holding everything
        int c = 1;
        int r = rootConditioned ? 1 : 0;
        int[] step = new int[k];
        for (int i = k; i >= 1; i--) {
            step[i - 1] = sampleLog(steps(f[i - 1], c, r, lp[i - 1]), random);
            switch (step[i - 1]) {
                case NEW -> c--;
                case EXTEND_ROOT -> r = 0;
                case JOIN -> c++;
                case JOIN_ROOT -> { c++; r = 0; }
                default -> { }
            }
        }

        // forwards: c runs of free lineages (a uniform composition of m), then replay the steps.
        // Items are clade indices >= 0 or distinct negative ids for free lineages; the root is
        // remembered as the item immediately to its right.
        List<List<Integer>> components = new ArrayList<>();
        Integer rightOfRoot = null;
        if (m > 0) {
            // the first c-1 shuffled positions cut the row of free lineages; the next one is not a cut,
            // so it is a uniformly chosen boundary inside a run
            List<Integer> positions = new ArrayList<>(m - 1);
            for (int j = 1; j < m; j++) positions.add(j);
            for (int j = 0; j < Math.min(c, m - 1); j++) {
                Collections.swap(positions, j, j + random.nextInt(m - 1 - j));
            }
            boolean[] cut = new boolean[m];
            for (int j = 0; j < c - 1; j++) cut[positions.get(j)] = true;
            if (r == 1) rightOfRoot = -1 - positions.get(c - 1);
            for (int j = 0; j < m; j++) {
                if (j == 0 || cut[j]) components.add(new ArrayList<>());
                components.getLast().add(-1 - j);
            }
        }
        for (int i = 0; i < k; i++) {
            Integer clade = order[i];
            switch (step[i]) {
                case NEW -> components.add(random.nextInt(components.size() + 1), new ArrayList<>(List.of(clade)));
                case EXTEND, EXTEND_ROOT -> {
                    List<Integer> component = components.get(random.nextInt(components.size()));
                    boolean left = random.nextBoolean();
                    if (step[i] == EXTEND_ROOT) rightOfRoot = left ? component.getFirst() : clade;
                    component.add(left ? 0 : component.size(), clade);
                }
                default -> {
                    int j = random.nextInt(components.size() - 1);
                    List<Integer> right = components.remove(j + 1);
                    if (step[i] == JOIN_ROOT) rightOfRoot = random.nextBoolean() ? clade : right.getFirst();
                    components.get(j).add(clade);
                    components.get(j).addAll(right);
                }
            }
        }

        List<Integer> items = components.getFirst();
        int[] slots = new int[k + m];
        for (int j = 0; j < slots.length; j++) slots[j] = Math.max(items.get(j), FREE);
        return new CladeArrangement(slots, rootConditioned ? items.indexOf(rightOfRoot) : 0);
    }

    /**
     * Log of the total weight of all arrangements: log Xi(p, m), or log Phi(p, m) when one of the
     * boundaries is the root.
     *
     * @param logP            log p_i for each clade
     * @param m               number of free lineages
     * @param rootConditioned whether one of the boundaries is the root
     */
    public static double logTotalWeight(double[] logP, int m, boolean rootConditioned) {
        double[][][] f = weights(sorted(logP, youngestFirst(logP)), m, rootConditioned);
        return f[logP.length][1][rootConditioned ? 1 : 0];
    }

    /** Clade indices from youngest (largest p) to oldest. */
    private static Integer[] youngestFirst(double[] logP) {
        Integer[] order = new Integer[logP.length];
        Arrays.setAll(order, i -> i);
        Arrays.sort(order, (a, b) -> Double.compare(logP[b], logP[a]));
        return order;
    }

    private static double[] sorted(double[] logP, Integer[] order) {
        double[] lp = new double[logP.length];
        Arrays.setAll(lp, i -> logP[order[i]]);
        return lp;
    }

    /**
     * f[i][c][r]: log total weight with i clades inserted, c components, and the root placed (r = 1) or
     * not (r = 0). The k-i remaining clades can join at most k-i+1 components, so larger c are skipped.
     */
    private static double[][][] weights(double[] lp, int m, boolean rootConditioned) {
        int k = lp.length;
        double[][][] f = new double[k + 1][k + 3][2];
        for (double[][] fi : f) for (double[] fic : fi) fic[0] = fic[1] = Double.NEGATIVE_INFINITY;
        if (m == 0) f[0][0][0] = 0.0;
        double logBinomial = 0.0;                                       // log C(m-1, c-1)
        for (int c = 1; c <= Math.min(m, k + 1); c++) {
            f[0][c][0] = logBinomial;
            f[0][c][1] = logBinomial + Math.log(m - c);                 // root inside a run of free lineages
            logBinomial += Math.log(m - c) - Math.log(c);
        }
        for (int i = 1; i <= k; i++) {
            for (int c = 1; c <= k - i + 1; c++) {
                for (int r = 0; r <= (rootConditioned ? 1 : 0); r++) {
                    f[i][c][r] = logSum(steps(f[i - 1], c, r, lp[i - 1]));
                }
            }
        }
        return f;
    }

    /** Log weights of the steps into (c components, root flag r) when inserting a clade with log p = lp. */
    private static double[] steps(double[][] previous, int c, int r, double lp) {
        double logC = Math.log(c);
        double none = Double.NEGATIVE_INFINITY;
        return new double[]{
                logC + previous[c - 1][r],                                                    // NEW
                logC + Math.log(2) + lp + previous[c][r],                                     // EXTEND
                r == 1 ? logC + Math.log(2) + previous[c][0] : none,                          // EXTEND_ROOT
                logC + 2 * lp + previous[c + 1][r],                                           // JOIN
                r == 1 ? logC + Math.log(2) + lp + previous[c + 1][0] : none                  // JOIN_ROOT
        };
    }

    private static double logSum(double[] x) {
        double max = Double.NEGATIVE_INFINITY;
        for (double v : x) max = Math.max(max, v);
        if (max == Double.NEGATIVE_INFINITY) return max;
        double sum = 0.0;
        for (double v : x) sum += Math.exp(v - max);
        return max + Math.log(sum);
    }

    private static int sampleLog(double[] logWeights, RandomGenerator random) {
        double total = logSum(logWeights);
        double u = random.nextDouble();
        int last = -1;
        for (int j = 0; j < logWeights.length; j++) {
            if (logWeights[j] == Double.NEGATIVE_INFINITY) continue;
            last = j;
            u -= Math.exp(logWeights[j] - total);
            if (u < 0) return j;
        }
        if (last < 0) throw new IllegalStateException("No valid arrangement of the calibrated clades.");
        return last;
    }
}
