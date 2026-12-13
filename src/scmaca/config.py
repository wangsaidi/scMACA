"""
config.py  (scMACA_v5)
======================
Configuration for scMACA. The single entry point is scmaca.run_scmaca().
"""


class Config:
    # ---------------- 0. General ----------------
    BATCH_COLUMN = "batch"
    CELLTYPE_COLUMN = "cell_type"
    SEED = 18

    # ---------------- 1. Preprocessing ----------------
    MIN_CELLS_PER_GENE = 3
    MIN_GENES_PER_CELL = 200
    SCALE_FACTOR = 1e4
    HVG_N_BINS = 20
    HVG_MEAN_LOW = 0.01
    HVG_MEAN_HIGH = 5.0
    HVG_DISP_LOW = 0.25
    HVG_DISP_HIGH = float("inf")
    HVG_FALLBACK_TOPN = 2000

    # ---------------- 2. SNN graph ----------------
    PCA_N_COMPONENTS = 40
    KNN_K = 20
    SNN_PRUNE = 1.0 / 15.0

    # ---------------- 3. Multi-resolution Leiden ----------------
    LEIDEN_RESOLUTIONS = [0.02, 0.06, 0.1, 0.3, 0.5, 0.7, 0.9, 1.1, 1.3, 1.5]

    # ---------------- 4. Cluster number estimation ----------------
    DREAM_K_MAX = 30
    DREAM_K_MIN = 2
    DREAM_CLIP_NEGATIVE = True
    DREAM_TW_QUANTILE = 2.0234
    K_FLOOR_FROM_STRUCTURE = True
    K_CEIL_FROM_STRUCTURE = True
    K_CEIL_MARGIN = 3

    # ---------------- 5. Hierarchical clustering ----------------
    HC_LINKAGE = "average"
    MERGE_SMALL_CLUSTERS = True
    MIN_CLUSTER_SIZE = 10  # 10

    # ---------------- 6. Confident cells ----------------
    CONFIDENT_QUANTILE = 0.75
    MIN_CONFIDENT = 3
    # Reproducibility-only ablation switch. False preserves the archived code.
    CONFIDENT_USE_ALL = False

    # ---------------- 7. Meta-types ----------------
    META_MERGE = True
    DE_LOGFC = 0.5
    DE_COHEN = 0.8
    META_MIN_DE = 10

    # ---------------- 8. Marker genes (meta-type level, one-vs-rest) ----------------
    MARKER_PVAL = 0.05
    MARKER_LOGFC = 0.25
    MARKER_MIN_PCT = 0.25

    # ---------------- 9. Cross-batch compatibility whitelist ----------------
    MARKER_BONUS = 0.0

    CROSS_MODAL = False  # False

    #  --- (A) Same-modality parameters (used when CROSS_MODAL=False) ---
    SIM_METHOD = "pearson"
    SIM_MAX_TWO_CENTERINGS = False
    SIM_TOP_GENE_FRAC = 1.0
    RBH_RESCUE = False
    SIM_CUTOFF = 0.3
    SIM_REL = 0.6
    SIM_CUTOFF_RBH = 0.05
    # "global" preserves the archived same-modality implementation.
    # Other values are explicit prospective ablations, not historical settings.
    SIM_CENTERING = "global"  # global | within | max
    # Prospective controls; threshold preserves the inherited decisions.
    MATCH_POLICY = "threshold"  # threshold | all_crossbatch | unique_rbh

    #  --- (B) Cross-modality parameters (used when CROSS_MODAL=True) ---
    CM_SIM_METHOD = "spearman"
    CM_SIM_MAX_TWO_CENTERINGS = True
    CM_SIM_TOP_GENE_FRAC = 0.6
    CM_RBH_RESCUE = True
    CM_SIM_CUTOFF = 0.3
    CM_SIM_REL = 0.6
    CM_SIM_CUTOFF_RBH = 0.05
    CM_SIM_CENTERING = "max"  # global | within | max

    # ---------------- 10. Integration ----------------
    INTEGRATE_MODE = "centroid_mnn"   # "centroid" or "centroid_mnn"
    ANCHOR_PCA_DIM = 50
    ANCHOR_PER_BATCH_ZSCORE = True
    ANCHOR_ROBUST_CENTROID = True
    ANCHOR_SIGMA_SCALE = 1.0
    ANCHOR_SELF_WEIGHT = 1.0
    ANCHOR_ADAPTIVE_BW = True
    ANCHOR_SPECIFIC_RIGID_BORROW = True
    ANCHOR_UNMATCHED_POLICY = "rigid_borrow"  # rigid_borrow | kernel | none
    ANCHOR_SMOOTHING = True
    # Changes alignment anchors only, without changing upstream discovery.
    ANCHOR_USE_ALL_CELLS = False
    BATCH_ORDER_OVERRIDE = None
    ANCHOR_ROUNDS = 2
    MNN_K = 15
    MNN_SIGMA_SCALE = 1.0
    MNN_MAX_ANCHORS = 2000

    # ---------------- 11. Output ----------------
    EMBED_COL_PREFIX = "scMACA_"


config = Config()
