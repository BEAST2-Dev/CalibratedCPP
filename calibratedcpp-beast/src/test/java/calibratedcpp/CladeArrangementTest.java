package calibratedcpp;

import beast.base.util.Randomizer;
import org.junit.jupiter.api.Test;

import java.util.Arrays;
import java.util.HashMap;
import java.util.Map;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

/** The interaction sums and the sampled arrangements against enumeration of all arrangements. */
public class CladeArrangementTest {

    private static final int FREE = CladeArrangement.FREE;

    @Test
    void matchesEnumerationStemConditioned() {
        checkAgainstEnumeration(new double[]{0.1, 0.5, 0.9}, 2, false);
        checkAgainstEnumeration(new double[]{0.1, 0.4, 0.8}, 0, false);
        checkAgainstEnumeration(new double[]{0.2}, 4, false);
    }

    @Test
    void matchesEnumerationRootConditioned() {
        checkAgainstEnumeration(new double[]{0.1, 0.5, 0.9}, 2, true);
        checkAgainstEnumeration(new double[]{0.1, 0.4, 0.8}, 0, true);
        checkAgainstEnumeration(new double[]{0.2}, 4, true);
    }

    /** p = 0 for every clade (a saturated node-age CDF) must still give a valid arrangement. */
    @Test
    void handlesSaturatedCdf() {
        double none = Double.NEGATIVE_INFINITY;
        for (boolean root : new boolean[]{false, true}) {
            int[] slots = CladeArrangement.sample(new double[]{none, none, none}, 30, root).slots;
            assertEquals(33, slots.length);
            assertEquals(30, Arrays.stream(slots).filter(s -> s == FREE).count());
        }
    }

    /** Frequencies against prod min(p_a, p_b) over the boundaries, leaving out the root's own boundary. */
    private static void checkAgainstEnumeration(double[] p, int m, boolean root) {
        Map<String, Double> weights = new HashMap<>();
        enumerate(new int[p.length + m], 0, new boolean[p.length], m, p, root, weights);
        double total = weights.values().stream().mapToDouble(Double::doubleValue).sum();

        double[] logP = Arrays.stream(p).map(Math::log).toArray();
        assertEquals(Math.log(total), CladeArrangement.logTotalWeight(logP, m, root), 1e-12);

        int reps = 200_000;
        Randomizer.setSeed(42);
        Map<String, Integer> counts = new HashMap<>();
        for (int i = 0; i < reps; i++) {
            CladeArrangement a = CladeArrangement.sample(logP, m, root);
            counts.merge(Arrays.toString(a.slots) + a.rootBoundary, 1, Integer::sum);
        }

        assertTrue(weights.keySet().containsAll(counts.keySet()), "sampled an impossible arrangement");
        for (Map.Entry<String, Double> e : weights.entrySet()) {
            double expected = e.getValue() / total;
            double se = Math.sqrt(expected * (1 - expected) / reps);
            assertEquals(expected, counts.getOrDefault(e.getKey(), 0) / (double) reps, 5 * se + 1e-4, e.getKey());
        }
    }

    private static void enumerate(int[] slots, int i, boolean[] used, int free, double[] p, boolean root,
                                  Map<String, Double> weights) {
        if (i == slots.length) {
            for (int b = root ? 1 : 0; b < (root ? slots.length : 1); b++) {
                double w = 1.0;
                for (int j = 1; j < slots.length; j++) {
                    if (j != b) w *= Math.min(prob(slots[j - 1], p), prob(slots[j], p));
                }
                weights.put(Arrays.toString(slots) + b, w);
            }
            return;
        }
        if (free > 0) {
            slots[i] = FREE;
            enumerate(slots, i + 1, used, free - 1, p, root, weights);
        }
        for (int c = 0; c < p.length; c++) {
            if (used[c]) continue;
            used[c] = true;
            slots[i] = c;
            enumerate(slots, i + 1, used, free, p, root, weights);
            used[c] = false;
        }
    }

    private static double prob(int slot, double[] p) {
        return slot == FREE ? 1.0 : p[slot];
    }

    /** More clades than a table over subsets of clades could hold. */
    @Test
    void manyClades() {
        double[] logP = new double[60];
        Arrays.fill(logP, Math.log(0.3));
        // equal p: every boundary that touches a clade has weight 0.3, so without free lineages Xi = 60! 0.3^59
        double logFactorial = 0.0;
        for (int i = 2; i <= 60; i++) logFactorial += Math.log(i);
        assertEquals(logFactorial + 59 * Math.log(0.3), CladeArrangement.logTotalWeight(logP, 0, false), 1e-9);
        assertEquals(logFactorial + Math.log(59) + 58 * Math.log(0.3), CladeArrangement.logTotalWeight(logP, 0, true), 1e-9);
    }
}
