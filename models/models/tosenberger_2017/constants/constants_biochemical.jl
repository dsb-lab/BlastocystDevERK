# Tosenberger et al. (2017), Fig. 1c and Supplementary Tables S1 and S3.
# State order follows the other ERK models: Nanog, Gata6, secreted Fgf4,
# active ERK fraction, Fgfr2.
const vsg1 = 1.202
const vsg2 = 1.0
const vsn1 = 0.856
const vsn2 = 1.0
const vsfr1 = 2.8
const vsfr2 = 2.8
const vsf = 0.3
const va = 20.0
const vin = 3.3
const kdg = 1.0
const kdn = 1.0
const kdfr = 1.0
const kdf = 2.0

const Kag1 = 0.28
const Kag2 = 0.55
const Kan = 0.55
const Kafr = 0.5
const Kaf = 0.75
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
const x_hill = 1
const y_hill = 1
const z_hill = 4

const fmax = 3.0
const t_half = 0.2
const paper_duration = 60.0

# In1 initial concentrations from Supplementary Table S3.
const states0 = [0.1, 0.1, 0.066, 0.1, 1.0]
const states0sd = zeros(5)

# The common simulator's division noise supplies heterogeneity in this
# comparison. Its magnitude is the same as in the other ERK models.
const sigma_var = 0.3
