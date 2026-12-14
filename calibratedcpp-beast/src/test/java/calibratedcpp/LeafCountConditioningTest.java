package calibratedcpp;

import beast.base.evolution.alignment.Taxon;
import beast.base.evolution.alignment.TaxonSet;
import beast.base.evolution.tree.Tree;
import beast.base.evolution.tree.TreeParser;
import beast.base.spec.domain.NonNegativeReal;
import beast.base.spec.domain.PositiveReal;
import beast.base.spec.domain.Real;
import beast.base.spec.domain.UnitInterval;
import beast.base.spec.inference.parameter.RealScalarParam;
import beast.base.spec.inference.parameter.RealVectorParam;
import org.junit.jupiter.api.Test;

import java.util.Arrays;
import java.util.List;

import static org.junit.jupiter.api.Assertions.*;

/**
 * The regular (unconditioned on calibrations) tree prior conditioned on the root age r, with and without
 * also conditioning on the number of leaves n (Supporting Information, Proposition 1, cases iii and iv):
 * <pre>
 *   f(tree | r)    = 2^{n-1}/n! * (1-Q(r))^2      * prod_{i != root} q(t_i)
 *   f(tree | n, r) = 2^{n-1}/n! * 1/(n-1)         * prod_{i != root} q(t_i)/Q(r)
 * </pre>
 * The node-age law of the constant-rate birth-death process with sampling rho is written out here
 * independently of the model code: 1 - Q(t) = 1 / (1 + rho*lambda*(e^{rt}-1)/r), r = lambda - mu,
 * and q(t) = rho*lambda*e^{rt} (1-Q(t))^2.
 */
public class LeafCountConditioningTest {

    private static final double LAMBDA = 2.0, MU = 1.0, RHO = 0.1;

    private static double survival(double t) {
        double r = LAMBDA - MU;
        return 1.0 / (1.0 + RHO * LAMBDA * Math.expm1(r * t) / r);
    }

    private static double logQ(double t) {
        return Math.log1p(-survival(t));
    }

    private static double logq(double t) {
        double r = LAMBDA - MU;
        return Math.log(RHO * LAMBDA) + r * t + 2 * Math.log(survival(t));
    }

    private static double logFactorial(int n) {
        double s = 0;
        for (int i = 2; i <= n; i++) s += Math.log(i);
        return s;
    }

    private static Tree tree(String newick) {
        Tree t = new TreeParser();
        t.initByName("newick", newick, "IsLabelledNewick", true, "adjustTipHeights", true);
        return t;
    }

    private static CalibratedBirthDeathModel constantBD(Tree tree, boolean fixedN, Object... extra) {
        CalibratedBirthDeathModel m = new CalibratedBirthDeathModel();
        Object[] args = {"tree", tree, "conditionOnRoot", true, "conditionOnLeafCount", fixedN,
                "birthRate", new RealScalarParam<>(LAMBDA, Real.INSTANCE),
                "deathRate", new RealScalarParam<>(MU, Real.INSTANCE),
                "rho", new RealScalarParam<>(RHO, Real.INSTANCE)};
        Object[] all = Arrays.copyOf(args, args.length + extra.length);
        System.arraycopy(extra, 0, all, args.length, extra.length);
        m.initByName(all);
        return m;
    }

    // Five leaves, root age 3, non-root node ages 1, 0.5 and 1.5.
    private static final String NEWICK5 = "((A:1,B:1):2,((C:0.5,D:0.5):1,E:1.5):1.5);";
    private static final double ROOT5 = 3.0;
    private static final double[] NONROOT5 = {1.0, 0.5, 1.5};

    @Test
    public void fixedLeafCountMatchesCaseIV() {
        int n = 5;
        double expected = (n - 1) * Math.log(2) - logFactorial(n) - Math.log(n - 1);
        for (double t : NONROOT5) expected += logq(t) - logQ(ROOT5);

        assertEquals(expected, constantBD(tree(NEWICK5), true).calculateTreeLogLikelihood(tree(NEWICK5)), 1e-9);
    }

    @Test
    public void rootOnlyMatchesCaseIII() {
        int n = 5;
        double expected = (n - 1) * Math.log(2) - logFactorial(n) + 2 * Math.log(survival(ROOT5));
        for (double t : NONROOT5) expected += logq(t);

        assertEquals(expected, constantBD(tree(NEWICK5), false).calculateTreeLogLikelihood(tree(NEWICK5)), 1e-9);
    }

    @Test
    public void caseIIIOverCaseIVIsProbabilityOfLeafCount() {
        // f(tree | r) / f(tree | n, r) = P(N = n | r) = (n-1) Q(r)^{n-2} (1-Q(r))^2
        int n = 5;
        Tree t = tree(NEWICK5);
        double diff = constantBD(t, false).calculateTreeLogLikelihood(t) - constantBD(t, true).calculateTreeLogLikelihood(t);
        assertEquals(Math.log(n - 1) + (n - 2) * logQ(ROOT5) + 2 * Math.log(survival(ROOT5)), diff, 1e-9);
    }

    @Test
    public void integratesToOneForThreeLeaves() {
        // n = 3, root age r: one non-root node at age t in (0, r) and 3 labelled topologies of equal density.
        // f(tree | n, r) must integrate to 1; f(tree | r) integrates to P(N = 3 | r) = 2 Q(r) (1-Q(r))^2.
        double r = 2.5;
        int steps = 2000;                     // Simpson's rule on (0, r)
        double h = r / steps, fixedN = 0, rootOnly = 0;
        for (int k = 0; k <= steps; k++) {
            double t = Math.min(Math.max(k * h, 1e-9), r - 1e-9);
            String newick = "((A:" + t + ",B:" + t + "):" + (r - t) + ",C:" + r + ");";
            double w = (k == 0 || k == steps) ? 1 : (k % 2 == 1 ? 4 : 2);
            fixedN += w * Math.exp(constantBD(tree(newick), true).calculateTreeLogLikelihood(tree(newick)));
            rootOnly += w * Math.exp(constantBD(tree(newick), false).calculateTreeLogLikelihood(tree(newick)));
        }
        fixedN *= 3 * h / 3;
        rootOnly *= 3 * h / 3;
        assertEquals(1.0, fixedN, 1e-6);
        assertEquals(2 * Math.exp(logQ(r)) * Math.pow(survival(r), 2), rootOnly, 1e-6);
    }

    @Test
    public void calibrationsListedButNotConditionedOnDoNotChangeIt() {
        Taxon c = new Taxon(); c.setID("C");
        Taxon d = new Taxon(); d.setID("D");
        Taxon e = new Taxon(); e.setID("E");
        List<TaxonSet> cals = Arrays.asList(new TaxonSet(Arrays.asList(c, d)), new TaxonSet(Arrays.asList(c, d, e)));
        Tree t = tree(NEWICK5);
        double without = constantBD(t, true).calculateTreeLogLikelihood(t);
        double with = constantBD(t, true, "calibrations", cals, "conditionOnCalibrations", false)
                .calculateTreeLogLikelihood(t);
        assertEquals(without, with, 1e-12);
    }

    @Test
    public void skylineModelWithConstantRatesAgrees() {
        Tree t = tree(NEWICK5);
        SkylineParameter birth = new SkylineParameter();
        birth.initByName("values", new RealVectorParam<>(new double[]{LAMBDA}, NonNegativeReal.INSTANCE));
        SkylineParameter death = new SkylineParameter();
        death.initByName("values", new RealVectorParam<>(new double[]{MU}, NonNegativeReal.INSTANCE));
        CalibratedBirthDeathSkylineModel sky = new CalibratedBirthDeathSkylineModel();
        sky.initByName("tree", t, "conditionOnRoot", true, "conditionOnLeafCount", true,
                "birthRate", birth, "deathRate", death,
                "rho", new RealScalarParam<>(RHO, UnitInterval.INSTANCE));
        assertEquals(constantBD(t, true).calculateTreeLogLikelihood(t), sky.calculateTreeLogLikelihood(t), 1e-9);
    }

    @Test
    public void requiresRootConditioning() {
        Tree t = tree(NEWICK5);
        CalibratedBirthDeathModel m = new CalibratedBirthDeathModel();
        assertThrows(RuntimeException.class, () -> m.initByName("tree", t,
                "origin", new RealScalarParam<>(5.0, PositiveReal.INSTANCE), "conditionOnLeafCount", true,
                "birthRate", new RealScalarParam<>(LAMBDA, Real.INSTANCE),
                "deathRate", new RealScalarParam<>(MU, Real.INSTANCE),
                "rho", new RealScalarParam<>(RHO, Real.INSTANCE)));
    }
}
