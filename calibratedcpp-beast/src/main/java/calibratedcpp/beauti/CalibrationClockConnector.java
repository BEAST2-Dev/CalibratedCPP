package calibratedcpp.beauti;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

import beast.base.core.BEASTInterface;
import beast.base.core.Input;
import beast.base.evolution.alignment.TaxonSet;
import beast.base.evolution.tree.Tree;
import beast.base.spec.evolution.likelihood.GenericTreeLikelihood;
import beast.base.inference.CompoundDistribution;
import beast.base.inference.Distribution;
import beast.base.inference.StateNode;
import beast.base.spec.evolution.tree.MRCAPrior;
import beastfx.app.inputeditor.BeautiDoc;
import calibrationprior.CalibrationCladePrior;
import calibrationprior.CalibrationDistribution;
import calibrationprior.CalibrationPrior;

public class CalibrationClockConnector {

    /** Template entry point: {@code <connect method='calibratedcpp.beauti.CalibrationClockConnector.scrub'/>}. */
    public static void scrub(BeautiDoc doc) {
        CompoundDistribution prior =
                (doc.pluginmap.get("prior") instanceof CompoundDistribution c) ? c : null;

        // A partition can have several wrappers in the pluginmap (one per tree-prior template, only
        // one connected), so combine them rather than letting an inactive one override the active one.
        Map<String, Boolean> calibrated = new HashMap<>();

        // Snapshot the pluginmap: detachFromTree mutates it via unregisterPlugin.
        for (BEASTInterface bi : new ArrayList<>(doc.pluginmap.values())) {
            // Point 1: estimate the clock only when an active wrapper carries a real calibration
            // (a bound or distribution) — not an empty or monophyly-only wrapper.
            if (bi instanceof CalibrationDistribution wrapper)
                calibrated.merge(partitionOf(wrapper), hasCalibration(doc, prior, wrapper), Boolean::logicalOr);

            // Point 3: detach any MRCAPrior that is not a live child of an active wrapper, so core
            // setClockRate stops seeing it via tree.getOutputs().
            if (bi instanceof MRCAPrior mrca && !isLive(prior, mrca))
                detachFromTree(doc, mrca);
        }

        // Respect BEAUti's "Automatic set clock rate" option.
        if (doc.autoSetClockRate)
            calibrated.forEach((partition, isCalibrated) ->
                    setClockEstimated(doc, partition, isCalibrated || hasTipDates(doc, partition)));
    }

    /**
     * Brings the children of this partition's wrappers in line with the calibrations just saved.
     * Without this a deleted calibration stays connected through its wrapper, so it is still written
     * to the XML and still makes {@link #scrub} estimate the clock rate.
     */
    static void refreshWrappers(BeautiDoc doc, String partition, List<TaxonSet> calibrations) {
        Set<String> liveIds = new HashSet<>();
        List<CalibrationCladePrior> cladePriors = new ArrayList<>();
        for (TaxonSet ts : calibrations) {
            liveIds.add(ts.getID());
            String ccpId = ts.getID().replaceFirst("^TaxonSet\\.", "CalibrationCladePrior.");
            if (doc.pluginmap.get(ccpId) instanceof CalibrationCladePrior ccp) cladePriors.add(ccp);
        }

        for (BEASTInterface bi : new ArrayList<>(doc.pluginmap.values())) {
            if (!(bi instanceof CalibrationDistribution wrapper) || !partitionOf(wrapper).equals(partition)) continue;
            List<Distribution> children = wrapper.pDistributions.get();

            for (Distribution child : new ArrayList<>(children)) {
                if (child instanceof MRCAPrior mrca && (mrca.taxonsetInput.get() == null
                        || !liveIds.contains(mrca.taxonsetInput.get().getID()))) {
                    children.remove(mrca);
                    detachFromTree(doc, mrca);
                }
            }

            // Deleting the last MRCAPrior leaves the wrapper empty: fall back to CalibrationPrior mode.
            String cpId = wrapper.getID().replace("CalibrationDistribution", "CalibrationPrior");
            if (children.isEmpty() && doc.pluginmap.get(cpId) instanceof CalibrationPrior cp) children.add(cp);

            for (Distribution child : children) {
                if (child instanceof CalibrationPrior cp) {
                    cp.cladesInput.get().clear();
                    cp.cladesInput.get().addAll(cladePriors);
                }
            }
        }
    }

    /** Tip dates also inform the clock rate, so losing all calibrations must not fix it. */
    private static boolean hasTipDates(BeautiDoc doc, String partition) {
        return doc.pluginmap.get("Tree." + partition) instanceof Tree tree && tree.hasDateTrait();
    }

    /** True when the wrapper is connected to the prior AND has a real (bounded) calibration for its
     *  partition. Monophyly-only entries have no CalibrationCladePrior, so they do not estimate the clock. */
    private static boolean hasCalibration(BeautiDoc doc, CompoundDistribution prior, CalibrationDistribution wrapper) {
        if (prior == null || !prior.pDistributions.get().contains(wrapper)) return false;

// fragile because sfx can be in pluginmap but not connected        
//        String sfx = "." + partitionOf(wrapper);
//        for (String id : doc.pluginmap.keySet())
//            if (id.startsWith("CalibrationCladePrior.") && id.endsWith(sfx)) return true;
        for (Distribution child : wrapper.pDistributions.get()) {
        	if (child instanceof CalibrationPrior cp) {
        		// we can assume cp is in same partition as wrapper, so we don't need to test for this here
        		// this is enforced by the way cp is created by CalibrationDistributionInputEditor
        		if (cp.getCalibrationCladePriors().size() > 0) {
        			return true;
        		}
        	}
            if (child instanceof MRCAPrior mrca && mrca.distInput.get() != null) return true;
        }
        return false;
    }

    /** An MRCAPrior is "live" iff it is a child of a wrapper that is itself active. */
    private static boolean isLive(CompoundDistribution prior, MRCAPrior mrca) {
        if (prior == null) return false;
        for (Distribution d : prior.pDistributions.get())
            if (d instanceof CalibrationDistribution wrapper && wrapper.pDistributions.get().contains(mrca))
                return true;
        return false;
    }

    /** Removes the MRCAPrior from its Tree's output set and the pluginmap, so setClockRate can't see it. */
    private static void detachFromTree(BeautiDoc doc, MRCAPrior mrca) {
        Object tree = inputValue(mrca, "tree");
        if (tree instanceof BEASTInterface t) t.getOutputs().remove(mrca);
        doc.unregisterPlugin(mrca);
    }

    /** Sets the partition's clock-rate StateNode to estimated, mirroring BeautiDoc.setClockRate's traversal. */
    private static void setClockEstimated(BeautiDoc doc, String partition, boolean estimateClock) {
        if (!(doc.pluginmap.get("likelihood") instanceof CompoundDistribution likelihood)) return;
        // 'partition' already carries the "t:" prefix (e.g. "t:align"), so the tree id is "Tree." + it.
        Object tree = doc.pluginmap.get("Tree." + partition);
        for (Distribution d : likelihood.pDistributions.get()) {
            if (!(d instanceof GenericTreeLikelihood tl)) continue;
            if (tree != null && tl.treeInput.get() != tree) continue;
            BEASTInterface clock = tl.branchRateModelInput.get();
            if (clock != null && inputValue(clock, "clock.rate") instanceof StateNode rate)
                rate.isEstimatedInput.setValue(estimateClock, rate);
        }
    }

    /** Value of a named input, or {@code null} if the object has no such input. */
    private static Object inputValue(BEASTInterface o, String name) {
        try {
            Input<?> in = o.getInput(name);
            return in == null ? null : in.get();
        } catch (Exception e) {
            return null;
        }
    }

    /** Partition suffix from a wrapper ID (CalibrationDistribution.{p} or CalibrationDistributionADB.{p}). */
    private static String partitionOf(CalibrationDistribution wrapper) {
        return wrapper.getID().replaceFirst("^CalibrationDistribution(ADB)?\\.", "");
    }
}
