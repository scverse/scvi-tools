from typing import NamedTuple


class _METRIC_KEYS_NT(NamedTuple):
    # classification
    ACCURACY_KEY: str = "accuracy"
    F1_SCORE_KEY: str = "f1_score"
    CALIBRATION_ERROR_KEY: str = "calibration_error"
    CLASSIFICATION_LOSS_KEY: str = "classification_loss"


METRIC_KEYS = _METRIC_KEYS_NT()
