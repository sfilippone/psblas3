/*
 * Fused kernels for the s-step CG (sStepCv2, inner_dscg_v2), real double precision.
 *
 *  psi_cuda_d_sstep_gram    local part of the Gram data in one pass over the
 *                           vectors, [P Z r]^T [Q r], returned in the layout
 *                           of temp_fa(s, 2*s+2) (see psb_d_cuda_sstep_mod)
 *  psi_cuda_d_sstep_upd2    Z = Z + P*beta and Q = Q + V*beta, one launch
 *  psi_cuda_d_sstep_upd2x   the same plus x = x + P*alpha, with P read once
 *  psi_cuda_d_sstep_r       r = r - V*alpha (x is then updated by upd2x)
 *  psi_cuda_d_sstep_xr      x = x + P*alpha and r = r - V*alpha, one launch
 *
 * The kernels are the templates of psi_cuda_sstep.cuh on double.
 */
#include "psi_cuda_sstep.cuh"

SSTEP_ENTRY_POINTS(psi_cuda_d_sstep, double)
