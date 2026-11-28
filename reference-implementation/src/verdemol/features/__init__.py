"""Featurizer registry and Tier-0 sanity baselines for Week 04."""

from verdemol.features.baselines import (
    BASELINE_VERSION,
    BaselineMetricRow,
    evaluate_split_baseline,
    main as baselines_main,
    run_all_baselines,
)
from verdemol.features.registry import (
    ATOM_COUNT_FEATURE_NAMES,
    FEATURIZER_REGISTRY,
    FEATURIZER_VERSION,
    AlignedFeatureSplit,
    FeatureMatrix,
    FeatureSpec,
    align_features_to_split,
    build_feature_cache,
    compute_features,
    get_feature_spec,
    load_cached_features,
    main as featurize_main,
)

__all__ = [
    "ATOM_COUNT_FEATURE_NAMES",
    "AlignedFeatureSplit",
    "BASELINE_VERSION",
    "BaselineMetricRow",
    "FEATURIZER_REGISTRY",
    "FEATURIZER_VERSION",
    "FeatureMatrix",
    "FeatureSpec",
    "align_features_to_split",
    "baselines_main",
    "build_feature_cache",
    "compute_features",
    "evaluate_split_baseline",
    "featurize_main",
    "get_feature_spec",
    "load_cached_features",
    "run_all_baselines",
]
