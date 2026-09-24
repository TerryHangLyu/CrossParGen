from __future__ import annotations

from typing import Any


def angle_class_from_audit(audit: dict[str, Any]) -> tuple[str, str, str]:
    """Return a fitted angle class without importing chemistry dependencies."""
    value = audit.get("expected_class_tuple")
    if isinstance(value, str):
        classes = tuple(value.split())
    elif isinstance(value, (list, tuple)):
        classes = tuple(str(item) for item in value)
    else:
        raise ValueError("Angle-fit audit does not define expected_class_tuple.")
    if len(classes) != 3 or any(not item for item in classes):
        raise ValueError(
            "Angle-fit expected_class_tuple must contain exactly three classes."
        )
    return classes
