"""Phase 3, stage B: the five models and the three algorithms.

Fixed hyperparameters, written here and not tuned against anything. Missing
values are handled by the pipeline, not by filling the table: gradient boosting
takes NaN natively, and the other two get a median imputation **plus a missing
indicator column**, so "no value" stays visible to the model instead of turning
into a median-looking value.
"""
from sklearn.compose import ColumnTransformer
from sklearn.ensemble import HistGradientBoostingClassifier, RandomForestClassifier
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

BLOCKS = ("chem", "mol", "cell", "faers")

MODELS = {
    "chemistry": ("chem",),
    "chemistry_molecular": ("chem", "mol"),
    "cellular": ("cell",),
    "integrated": ("chem", "mol", "cell"),
    "integrated_faers": ("chem", "mol", "cell", "faers"),
}

SEED = 20261230


def columns_for(blocks, header):
    out = []
    for name in header:
        if name.split("_")[0] in blocks:
            out.append(name)
    return out


def algorithm(name):
    if name == "logistic":
        return Pipeline([
            ("impute", SimpleImputer(strategy="median", add_indicator=True)),
            ("scale", StandardScaler()),
            ("model", LogisticRegression(max_iter=5000, C=1.0,
                                         class_weight="balanced",
                                         random_state=SEED)),
        ])
    if name == "random_forest":
        return Pipeline([
            ("impute", SimpleImputer(strategy="median", add_indicator=True)),
            ("model", RandomForestClassifier(
                n_estimators=500, min_samples_leaf=3, max_features="sqrt",
                class_weight="balanced_subsample", n_jobs=-1,
                random_state=SEED)),
        ])
    if name == "gradient_boosting":
        return HistGradientBoostingClassifier(
            max_iter=300, learning_rate=0.06, max_leaf_nodes=15,
            min_samples_leaf=10, l2_regularization=1.0, random_state=SEED)
    raise ValueError(name)


ALGORITHMS = ("logistic", "random_forest", "gradient_boosting")
