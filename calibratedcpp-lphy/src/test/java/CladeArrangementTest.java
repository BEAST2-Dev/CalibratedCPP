import calibratedcpp.lphy.prior.Calibration;
import calibratedcpp.lphy.prior.CalibrationArray;
import calibratedcpp.lphy.tree.CPPUtils;
import calibratedcpp.lphy.tree.CalibratedCPPTree;
import calibratedcpp.lphy.tree.CladeArrangement;
import lphy.base.evolution.tree.TimeTreeNode;
import lphy.core.model.Value;
import org.apache.commons.math3.random.Well19937c;
import org.junit.jupiter.api.Test;

import java.util.Arrays;
import java.util.HashMap;
import java.util.Map;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

/** The simulator must place calibrated clades (and the root) with the weights summed in the CPP density. */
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
            int[] slots = CladeArrangement.sample(new double[]{none, none, none}, 30, root, new Well19937c(1)).slots;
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
        Well19937c random = new Well19937c(42);
        Map<String, Integer> counts = new HashMap<>();
        for (int i = 0; i < reps; i++) {
            CladeArrangement a = CladeArrangement.sample(logP, m, root, random);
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

    /**
     * Four leaves with a calibrated cherry {A,B}: the probability that the other two leaves also form a
     * cherry is (2-p)/(2+p) given the stem age and 1/(1+2p) given the root age, p = 1 - Q(x)/Q(T).
     */
    @Test
    void fourLeafCherryProbability() {
        double lambda = 1.0, mu = 0.5, rho = 0.1, t = 2.0, x = 1.0;
        double p = 1 - CPPUtils.CDF(lambda, mu, rho, x) / CPPUtils.CDF(lambda, mu, rho, t);
        assertEquals((2 - p) / (2 + p), twoCherryFrequency(lambda, mu, rho, t, x, false), 0.012);
        assertEquals(1 / (1 + 2 * p), twoCherryFrequency(lambda, mu, rho, t, x, true), 0.012);
    }

    private static double twoCherryFrequency(double lambda, double mu, double rho, double t, double x, boolean root) {
        int reps = 50_000, hits = 0;
        for (int i = 0; i < reps; i++) {
            Calibration cherry = new Calibration(new String[]{"A", "B"}, x);
            Calibration[] calibrations = root
                    ? new Calibration[]{new Calibration(new String[]{"A", "B", "C", "D"}, t), cherry}
                    : new Calibration[]{cherry};
            TimeTreeNode node = new CalibratedCPPTree(new Value<>("", lambda), new Value<>("", mu), null, null,
                    new Value<>("", rho), new Value<>("", 4), new Value<>("", new CalibrationArray(calibrations)),
                    null, root ? null : new Value<>("", t), null).sample().value().getRoot();
            while (node.getChildren().size() == 1) node = node.getChildren().getFirst();   // skip the stem
            if (node.getChildren().stream().allMatch(c -> c.getLeafNames().length == 2)) hits++;
        }
        return hits / (double) reps;
    }
}
