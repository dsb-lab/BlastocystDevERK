# Bessonnard et al. (2014) network. Values transcribed from the coauthor's
# De Mot model materials, which state that these are the prior 2014 values.
# See README.md for provenance and the inaccessible 2014 supplement caveat.
# State order: NANOG, GATA6, secreted FGF4, active ERK, FGFR2.
const vsg1 = 1.202
const vsg2 = 1.0
const vsn1 = 0.856
const vsn2 = 1.0
const vsfr1 = 2.8
const vsfr2 = 2.8
const vsf = 0.6
const va = 20.0
const vin = 3.3
const kdg = 1.0
const kdn = 1.0
const kdfr = 1.0
const kdf = 0.0825

const Kag1 = 0.28
const Kag2 = 0.55
const Kan = 0.55
const Kafr = 0.5
const Kaf = 5.0
const Kig = 2.0
const Kin1 = 0.28
const Kin2 = 2.0
const Kifr = 0.5
const Ka = 0.7
const Kin = 0.7
const Kd = 2.0

const r_hill = 3
const s_hill = 4
const q_hill = 4
const u_hill = 3
const v_hill = 4
const w_hill = 4
const z_hill = 4

# Population initial state in the 2014 paper: G=0, N=0, FR=2.8,
# ERK=0.25, Fs=0.07, reordered for this repository's state convention.
const states0 = [0.0, 0.0, 0.07, 0.25, 2.8]
const states0sd = zeros(5)

# Heterogeneity is supplied by the existing division rule, matching the
# Tosenberger comparison. The paper instead perturbs perceived FGF4.
const sigma_var = 0.3
