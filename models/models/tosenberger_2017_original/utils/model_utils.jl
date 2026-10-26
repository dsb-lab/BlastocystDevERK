# The original biochemical equations are already implemented and audited.
include("../../tosenberger_2017/utils/model_utils.jl")

"""Published tenfold lineage rule; both low-expression factors remain uncommitted."""
function original_fate(nanog, gata6)
    if max(nanog, gata6) < low_expression_level
        return 0
    elseif nanog >= 10 * gata6
        return 1
    elseif gata6 >= 10 * nanog
        return 2
    end
    return 0
end

"""For figures only: distinguish precocious low-expression cells from mature ICM."""
function original_display_state(nanog, gata6)
    if max(nanog, gata6) < low_expression_level
        return 3
    end
    return original_fate(nanog, gata6)
end

