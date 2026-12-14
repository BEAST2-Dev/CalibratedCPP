package calibratedcpp;

import beast.base.core.Description;
import beast.base.core.Input;
import beast.base.evolution.speciation.SpeciesTreeDistribution;
import beast.base.evolution.tree.Node;
import beast.base.evolution.tree.TreeInterface;
import beast.base.spec.domain.PositiveReal;
import beast.base.spec.type.RealScalar;
import beast.base.evolution.alignment.TaxonSet;
import calibration.CalibrationForest;
import calibration.CalibrationNode;

import java.util.*;

/**
 * Species tree distribution for a coalescent point process conditioned on the ages of the mrca of clade calibrations.
 *
 * @author Marcus Overwater
 */

@Description("A general class of birth-death processes with incomplete extant sampling and conditioning on clade calibrations")
public abstract class CalibratedCoalescentPointProcess extends SpeciesTreeDistribution {
    public Input<RealScalar<PositiveReal>> originInput =
            new Input<>("origin", "Age of the origin (time of process start)", (RealScalar<PositiveReal>) null);

    public Input<Boolean> conditionOnRootInput =
            new Input<>("conditionOnRoot", "Whether the model is conditioned on the root age (default: false)", false);

    public Input<List<TaxonSet>> calibrationsInput =
            new Input<>("calibrations", "Taxon sets whose MRCAs the model is conditioned on.", new ArrayList<>());

    public Input<CalibrationForest> calibrationForestInput =
            new Input<>("calibrationForest", "Calibrations specified as a constraint tree in annotated "
                    + "Newick format. Alternative to listing taxon sets individually; "
                    + "exactly one of 'calibrations' or 'calibrationForest' should be provided.");

    public Input<Boolean> conditionOnCalibrationsInput =
            new Input<>("conditionOnCalibrations", "Boolean if the likelihood is conditioned on the clade calibrations (Default: true). " +
                    "For large trees with many calibrations it is recommended to set this to false and use the exchange operator.", true);

    public Input<Boolean> conditionOnLeafCountInput =
            new Input<>("conditionOnLeafCount", "With conditionOnRoot=true and conditionOnCalibrations=false, also "
                    + "condition on the number of leaves n: the n-2 non-root node ages are i.i.d. from the node-age "
                    + "law truncated to the root age, f(tree | n, root). This is the regular tree prior to compare "
                    + "with the calibrated one, which is already conditional on n. Default: false (conditioned on "
                    + "the root age only, f(tree | root)).", false);

    protected List<TaxonSet> calibrations;
    protected CalibrationForest calibrationForest;
    protected List<CalibrationNode> calibrationNodes;
    protected boolean conditionOnCalibrations;
    protected boolean conditionOnRoot;
    protected boolean conditionOnLeafCount;

    protected TreeInterface tree;
    protected Double origin;
    protected double rootAge;
    protected double maxTime;
    protected double[] logFactorials;

    @Override
    public void initAndValidate() {
        super.initAndValidate();

        tree = treeInput.get();
        calibrations = new ArrayList<>(calibrationsInput.get());

        calibrationForest = calibrationForestInput.get();
        if (calibrationForest != null) {
            if (!calibrations.isEmpty()) {
                throw new IllegalArgumentException(
                        "Provide calibrations via 'calibrations' or 'calibrationForest', not both.");
            }
            calibrations.addAll(calibrationForest.getTaxonSets());
        }
        conditionOnCalibrations = (!calibrations.isEmpty()) ? conditionOnCalibrationsInput.get() : false;
        int nTaxa = tree.getLeafNodeCount();

        conditionOnRoot = conditionOnRootInput.get();

        for (TaxonSet ts : calibrations) {
            if (ts.getTaxonCount() == nTaxa) {
                conditionOnRoot = true;
                calibrations.remove(ts);
                break;
            }
        }

        RealScalar<?> originParam = originInput.get();
        origin = (originParam != null) ? originParam.get() : null;

        if (origin == null && !conditionOnRoot) {
            throw new IllegalArgumentException("You must either provide an origin age or set conditionOnRoot=true.");
        }

        conditionOnLeafCount = conditionOnLeafCountInput.get();
        if (conditionOnLeafCount && !conditionOnRoot) {
            throw new IllegalArgumentException("conditionOnLeafCount is only implemented with conditionOnRoot=true.");
        }
        if (conditionOnLeafCount && nTaxa < 2) {
            throw new IllegalArgumentException("conditionOnLeafCount needs a tree with at least two leaves.");
        }

        logFactorials = new double[nTaxa + 1];
        logFactorials[0] = 0.0;
        for (int i = 1; i <= nTaxa; i++) {
            logFactorials[i] = logFactorials[i - 1] + Math.log(i);
        }

        if (conditionOnCalibrations) {
            calibrationForest = new CalibrationForest(calibrations);
            calibrationNodes = calibrationForest.getAllNodes();
        }

        rootAge = tree.getRoot().getHeight();

        if (!conditionOnRoot && origin < rootAge) {
            throw new RuntimeException("rootAge (" + rootAge + ") > origin (" + origin + "): Origin must be greater than root age.");
        }

        maxTime = conditionOnRoot ? rootAge : origin;
    }
    
    public abstract double calculateLogNodeAgeDensity(double time);
    
    public abstract double calculateLogNodeAgeCDF(double time);

    public double calculateUnConditionedTreeLogLikelihood(TreeInterface tree) {

        double logSurv = logSurvival(maxTime);
        double logP = Double.isFinite(logSurv) ? logSurv : 0.0;
        int numTaxa = tree.getLeafNodeCount();

        for (Node node : tree.getInternalNodes()) {
            double age = node.getHeight();
            logP += calculateLogNodeAgeDensity(age);
        }
        logP += (numTaxa - 1) * Math.log(2.0) - logFactorials[numTaxa]; // Ignore orientation and include labelling with factor of 2^{n-1}/n!
        return logP;
    }

    protected double computeCalibrationDensity(TreeInterface tree, CalibrationNode calibration) {
        // Sort children descending by height
        List<CalibrationNode> children = calibration.children;
        children.sort(Comparator.comparingDouble(c -> -c.getCommonAncestor(tree).getHeight())); // sorts children from oldest to youngest

        Node mrca = calibration.getCommonAncestor(tree);
        double cladeHeight = mrca.getHeight();
        int cladeSize = calibration.taxa.getTaxonSet().size();

        double logQ_t = calculateLogNodeAgeCDF(cladeHeight);
        double logS_t = calculateLogNodeAgeSurvival(cladeHeight);
        double logDensity = calculateLogNodeAgeDensity(cladeHeight);

        // Base case: leaf calibration
        if (children.isEmpty()) {
            logDensity += (cladeSize - 2) * logQ_t + Math.log(cladeSize - 1);
            return logDensity;
        }

        // Recursive case: internal calibration
        int numChildren = children.size();
        double[] logChildDensities = new double[numChildren];
        int[] childCladeSizes = new int[numChildren];
        double[] childCDFs = new double[numChildren];

        double[] logDiff = new double[numChildren];
        double[] logP = new double[numChildren];

        for (int i = 0; i < numChildren; i++) {
            CalibrationNode child = children.get(i);
            logChildDensities[i] = computeCalibrationDensity(tree, child);
            if (Double.isInfinite(logChildDensities[i])) {
                return Double.POSITIVE_INFINITY;
            }
            childCladeSizes[i] = child.taxa.getTaxonSet().size();
            // log(Q(t)-Q(x_i)) computed as log(S(x_i)-S(t)); the survivals stay distinct even
            // when both CDFs have saturated at 1, where the direct difference would underflow.
            childCDFs[i] = calculateLogNodeAgeSurvival(child.getCommonAncestor(tree).getHeight());
            logDiff[i] = logDiffExp(childCDFs[i], logS_t);
            if (Double.isInfinite(logDiff[i])) {
                return Double.POSITIVE_INFINITY;
            }
            logP[i] = logDiff[i] - logQ_t;
        }

        int sumChildSizes = Arrays.stream(childCladeSizes).sum();

        // Compute permutation sum over root locations
        logDensity += CladeArrangement.logTotalWeight(logP, cladeSize - sumChildSizes, true) - logFactorials[cladeSize];

        for (int i = 0; i < numChildren; i++) {
            logDensity += logFactorials[childCladeSizes[i]] + logChildDensities[i];
        }

        logDensity += logFactorials[cladeSize - sumChildSizes] + (cladeSize - sumChildSizes - 2 + numChildren) * logQ_t;

        return logDensity;
    }

    public double calculateMarginalLogDensityOfCalibrations(
            TreeInterface tree,
            CalibrationForest calibrationForest) {

        List<CalibrationNode> rootNodes = calibrationForest.getRoots();

        double logQ_t = calculateLogNodeAgeCDF(maxTime);
        double logS_t = calculateLogNodeAgeSurvival(maxTime);

        int numRoots = rootNodes.size();
        double[] logRootDensities = new double[numRoots];
        int[] rootCladeSizes = new int[numRoots];
        double[] rootCDFs = new double[numRoots];

        double[] logDiff = new double[numRoots];
        double[] logP = new double[numRoots];

        for (int i = 0; i < numRoots; i++) {
            logRootDensities[i] = computeCalibrationDensity(tree, rootNodes.get(i));
            if (Double.isInfinite(logRootDensities[i])) {
                return Double.POSITIVE_INFINITY;
            }
            rootCladeSizes[i] = rootNodes.get(i).taxa.getTaxonSet().size();
            rootCDFs[i] = calculateLogNodeAgeSurvival(rootNodes.get(i).getCommonAncestor(tree).getHeight());
            logDiff[i] = logDiffExp(rootCDFs[i], logS_t);
            if (Double.isInfinite(logDiff[i])) {
                return Double.POSITIVE_INFINITY;
            }
            logP[i] = logDiff[i] - logQ_t;
        }

        int numFreeLineages = tree.getLeafNodeCount() - Arrays.stream(rootCladeSizes).sum(); // number of free lineages

        double interactionSum = 0.0;
        double density = 0.0;
        if (conditionOnRoot) {
            density += calculateLogNodeAgeDensity(maxTime);
            if (numRoots > 0) {
                interactionSum += CladeArrangement.logTotalWeight(logP, numFreeLineages, true);
            }
            density += interactionSum + (numFreeLineages + numRoots - 2) * logQ_t + logFactorials[numFreeLineages] - logFactorials[tree.getLeafNodeCount()];
        } else {
            interactionSum += CladeArrangement.logTotalWeight(logP, numFreeLineages, false);
            density += interactionSum + (numFreeLineages + numRoots - 1) * logQ_t + logFactorials[numFreeLineages] - logFactorials[tree.getLeafNodeCount()];
        }

        for (int i = 0; i < numRoots; i++) {
            density += logFactorials[rootCladeSizes[i]] + logRootDensities[i];
        }

        return density;
    }

    @Override
    public double calculateTreeLogLikelihood(TreeInterface tree) {
        updateModel();

        if (!conditionOnRoot && origin < rootAge) {
            return Double.NEGATIVE_INFINITY;
        }

        logP = 0.0;

        logP += calculateUnConditionedTreeLogLikelihood(tree);
        if (!conditionOnRoot && !conditionOnCalibrations) {
            double logSurv = logSurvival(maxTime);
            logP += Double.isFinite(logSurv) ? 0.0 : logSurv;
        }

        if (conditionOnRoot && !conditionOnCalibrations) {
            if (conditionOnLeafCount) {
                // f(tree | n, r) = 2^{n-1}/n! * 1/(n-1) * prod_{i != root} q(t_i)/Q(r): remove the root's q(r)
                // and the survival that calculateUnConditionedTreeLogLikelihood added, then truncate the n-2
                // non-root node ages to the root age and divide by the n-1 positions of the root.
                int n = tree.getLeafNodeCount();
                double logSurv = logSurvival(maxTime);
                logP += -calculateLogNodeAgeDensity(maxTime) - (Double.isFinite(logSurv) ? logSurv : 0.0)
                        - (n - 2) * calculateLogNodeAgeCDF(maxTime) - Math.log(n - 1);
            } else {
                // f(tree | r) = 2^{n-1}/n! * (1-Q(r))^2 * prod_{i != root} q(t_i)
                logP += -calculateLogNodeAgeDensity(maxTime) + logSurvival(maxTime);
            }
        }

        if (conditionOnCalibrations) {
            for (CalibrationNode c : calibrationNodes) {
                Set<String> leafIDs = new HashSet<>();
                Node mrca = c.getCommonAncestor(tree);

                collectLeafTaxa(mrca, leafIDs);
                if (!leafIDs.equals(c.taxa.getTaxaNames())) {
                    return Double.NEGATIVE_INFINITY; // clade is not monophyletic!
                }
            }
            double marginalDensityOfCalibrations = calculateMarginalLogDensityOfCalibrations(tree, calibrationForest);
            if (marginalDensityOfCalibrations == Double.NEGATIVE_INFINITY) {
                return Double.NEGATIVE_INFINITY;
            }
            logP -=  marginalDensityOfCalibrations;
            double logSurv = logSurvival(maxTime);
            logP -= Double.isFinite(logSurv) ? logSurv : 0.0;
        }

        return logP;
    }

    private static double log1mExp(double x) {
        if (x >= 0.0) return Double.NEGATIVE_INFINITY; // 1 - exp(0) = 0
        return (x > Math.log(0.5)) ? Math.log(-Math.expm1(x)) : Math.log1p(-Math.exp(x));
    }

    /**
     * log(1 - Q(time)), the log survival function.
     * <p>
     * This generic fallback derives the complement from the log-CDF, which is only safe while
     * Q(time) stays away from 1.
     */
    public double calculateLogNodeAgeSurvival(double time) {
        return log1mExp(calculateLogNodeAgeCDF(time));
    }

    protected double logSurvival(double time) {
        return calculateLogNodeAgeSurvival(time);
    }

    private double logDiffExp(double a, double b) {
        if (b >= a) return Double.NEGATIVE_INFINITY;
        return a + log1mExp(b - a);
    }

    // tree methods
    private void collectLeafTaxa(Node node, Set<String> leafIDs) {
        if (node.isLeaf()) {
            leafIDs.add(node.getID());
        } else {
            for (int i = 0; i < node.getChildCount(); i++) {
                collectLeafTaxa(node.getChild(i), leafIDs);
            }
        }
    }

    public void updateModel() {
        origin = (originInput.get() != null) ? originInput.get().get() : null;
        rootAge = tree.getRoot().getHeight();
        maxTime = (conditionOnRoot) ? rootAge : origin;
    }

    // --- Accessors used by tree initialisers / other consumers ---

    /** Origin age (time of process start), or {@code null} when conditioning on the root. */
    public Double getOrigin() {
        return origin;
    }

    /** Whether the process is conditioned on the root age rather than an explicit origin. */
    public boolean isConditionOnRoot() {
        return conditionOnRoot;
    }

    /** Whether the likelihood is conditioned on the clade calibrations. */
    public boolean isConditionOnCalibrations() {
        return conditionOnCalibrations;
    }

    /**
     * Calibration clades the model is conditioned on, with any whole-tree (root) clade
     * removed by {@link #initAndValidate()}. Bound-free — carries clade structure only.
     */
    public List<TaxonSet> getCalibrations() {
        return calibrations;
    }

    @Override
    public boolean requiresRecalculation() {
        return true;
    }
}
