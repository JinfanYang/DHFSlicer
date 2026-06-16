#pragma once

//#define PER_PATCH_LOCAL_AVERAGE
#define STRONGER_WEIGHT_TO_SMALL_PATCHES

enum class AccessibilityType
{
    POSITIVE_DIR,
    NEGATIVE_DIR,
    BOTH_DIRS,
    NEITHER,
};
