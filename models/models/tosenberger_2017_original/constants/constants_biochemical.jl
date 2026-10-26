# Reuse the unchanged equations and Supplementary Table S1 values of the
# existing biochemical implementation. This model changes developmental
# conditions, not the published gene-regulatory network.
include("../../tosenberger_2017/constants/constants_biochemical.jl")

const in1_state = [0.1, 0.1, 0.066, 0.1, 1.0]
const in2_state = [0.1, 0.1, 0.066, 0.25, 2.8]
const low_expression_level = 1.0

