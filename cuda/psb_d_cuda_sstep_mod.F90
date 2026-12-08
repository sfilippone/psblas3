!
! Fused device kernels for the s-step CG (sStepCv2), double precision.
! Each function returns .true. when the operation was done on the device;
! on .false. nothing has been changed and the caller must take the generic
! path (vectors not of the CUDA types, s too large, or a device error).
!
module psb_d_cuda_sstep_mod
  use iso_c_binding
  use psb_base_mod
  use psb_d_cuda_vect_mod
  use psb_d_cuda_multivect_mod
  implicit none

  private
  public :: psb_d_cuda_sstep_gram, psb_d_cuda_sstep_upd2, psb_d_cuda_sstep_xr, &
       & psb_d_cuda_sstep_upd2x, psb_d_cuda_sstep_r

  integer(psb_ipk_), parameter :: sstep_maxs = 16

  interface
    function psi_cuda_d_sstep_gram(P, Z, r, Q, s, nr, res) &
         & result(res_info) bind(c, name='psi_cuda_d_sstep_gram')
      import
      type(c_ptr), value    :: P, Z, r, Q
      integer(c_int), value :: s, nr
      real(c_double)        :: res(*)
      integer(c_int)        :: res_info
    end function psi_cuda_d_sstep_gram

    function psi_cuda_d_sstep_upd2(P, Z, V, Q, beta, s, nr) &
         & result(res_info) bind(c, name='psi_cuda_d_sstep_upd2')
      import
      type(c_ptr), value    :: P, Z, V, Q
      real(c_double)        :: beta(*)
      integer(c_int), value :: s, nr
      integer(c_int)        :: res_info
    end function psi_cuda_d_sstep_upd2

    function psi_cuda_d_sstep_upd2x(P, Z, V, Q, beta, x, alpha, s, nr) &
         & result(res_info) bind(c, name='psi_cuda_d_sstep_upd2x')
      import
      type(c_ptr), value    :: P, Z, V, Q, x
      real(c_double)        :: beta(*), alpha(*)
      integer(c_int), value :: s, nr
      integer(c_int)        :: res_info
    end function psi_cuda_d_sstep_upd2x

    function psi_cuda_d_sstep_r(V, alpha, r, s, nr) &
         & result(res_info) bind(c, name='psi_cuda_d_sstep_r')
      import
      type(c_ptr), value    :: V, r
      real(c_double)        :: alpha(*)
      integer(c_int), value :: s, nr
      integer(c_int)        :: res_info
    end function psi_cuda_d_sstep_r

    function psi_cuda_d_sstep_xr(P, V, alpha, x, r, s, nr) &
         & result(res_info) bind(c, name='psi_cuda_d_sstep_xr')
      import
      type(c_ptr), value    :: P, V, x, r
      real(c_double)        :: alpha(*)
      integer(c_int), value :: s, nr
      integer(c_int)        :: res_info
    end function psi_cuda_d_sstep_xr
  end interface

contains

  ! res(s, 2*s+2) on output holds the local values
  !   res(i, j)     = P_i . Q_j,  res(i, s+j) = Z_i . Q_j,
  !   res(i, 2*s+1) = Z_i . r,    res(1, 2*s+2) = r . r,  zero elsewhere.
  function psb_d_cuda_sstep_gram(P, Z, r, Q, s, desc_a, res) result(handled)
    type(psb_d_multivect_type), intent(inout) :: P, Z, Q
    type(psb_d_vect_type), intent(inout)      :: r
    integer(psb_ipk_), intent(in)             :: s
    type(psb_desc_type), intent(in)           :: desc_a
    real(psb_dpk_), intent(inout)             :: res(:, :)
    logical :: handled

    integer(c_int) :: info

    handled = .false.
    if((s < 1) .or. (s > sstep_maxs)) return
    if((size(res, 1) /= s) .or. (size(res, 2) < 2*s + 2)) return
    select type(pv => P%v)
    type is(psb_d_multivect_cuda)
      select type(zv => Z%v)
      type is(psb_d_multivect_cuda)
        select type(qv => Q%v)
        type is(psb_d_multivect_cuda)
          select type(rv => r%v)
          type is(psb_d_vect_cuda)
            if(pv%is_host()) call pv%sync()
            if(zv%is_host()) call zv%sync()
            if(qv%is_host()) call qv%sync()
            if(rv%is_host()) call rv%sync()
            info = psi_cuda_d_sstep_gram(pv%deviceVect, zv%deviceVect, rv%deviceVect, &
                 & qv%deviceVect, s, desc_a%get_local_rows(), res)
            handled = (info == 0)
          end select
        end select
      end select
    end select
  end function psb_d_cuda_sstep_gram

  ! Z = Z + P*beta and Q = Q + V*beta
  function psb_d_cuda_sstep_upd2(P, Z, V, Q, beta, s, desc_a) result(handled)
    type(psb_d_multivect_type), intent(inout) :: P, Z, V, Q
    real(psb_dpk_), intent(in)                :: beta(:, :)
    integer(psb_ipk_), intent(in)             :: s
    type(psb_desc_type), intent(in)           :: desc_a
    logical :: handled

    integer(c_int) :: info
    real(c_double) :: beta_c(s*s)

    handled = .false.
    if((s < 1) .or. (s > sstep_maxs)) return
    if((size(beta, 1) /= s) .or. (size(beta, 2) /= s)) return
    beta_c = reshape(beta, [s*s])
    select type(pv => P%v)
    type is(psb_d_multivect_cuda)
      select type(zv => Z%v)
      type is(psb_d_multivect_cuda)
        select type(vv => V%v)
        type is(psb_d_multivect_cuda)
          select type(qv => Q%v)
          type is(psb_d_multivect_cuda)
            if(pv%is_host()) call pv%sync()
            if(zv%is_host()) call zv%sync()
            if(vv%is_host()) call vv%sync()
            if(qv%is_host()) call qv%sync()
            info = psi_cuda_d_sstep_upd2(pv%deviceVect, zv%deviceVect, vv%deviceVect, &
                 & qv%deviceVect, beta_c, s, desc_a%get_local_rows())
            if(info == 0) then
              call zv%set_dev()
              call qv%set_dev()
              handled = .true.
            end if
          end select
        end select
      end select
    end select
  end function psb_d_cuda_sstep_upd2

  ! x = x + P*alpha and r = r - V*alpha
  function psb_d_cuda_sstep_xr(P, V, alpha, x, r, s, desc_a) result(handled)
    type(psb_d_multivect_type), intent(inout) :: P, V
    real(psb_dpk_), intent(in)                :: alpha(:)
    type(psb_d_vect_type), intent(inout)      :: x, r
    integer(psb_ipk_), intent(in)             :: s
    type(psb_desc_type), intent(in)           :: desc_a
    logical :: handled

    integer(c_int) :: info
    real(c_double) :: alpha_c(s)

    handled = .false.
    if((s < 1) .or. (s > sstep_maxs)) return
    if(size(alpha) /= s) return
    alpha_c = alpha
    select type(pv => P%v)
    type is(psb_d_multivect_cuda)
      select type(vv => V%v)
      type is(psb_d_multivect_cuda)
        select type(xv => x%v)
        type is(psb_d_vect_cuda)
          select type(rv => r%v)
          type is(psb_d_vect_cuda)
            if(pv%is_host()) call pv%sync()
            if(vv%is_host()) call vv%sync()
            if(xv%is_host()) call xv%sync()
            if(rv%is_host()) call rv%sync()
            info = psi_cuda_d_sstep_xr(pv%deviceVect, vv%deviceVect, alpha_c, &
                 & xv%deviceVect, rv%deviceVect, s, desc_a%get_local_rows())
            if(info == 0) then
              call xv%set_dev()
              call rv%set_dev()
              handled = .true.
            end if
          end select
        end select
      end select
    end select
  end function psb_d_cuda_sstep_xr

  ! Z = Z + P*beta, Q = Q + V*beta and x = x + P*alpha (P read once)
  function psb_d_cuda_sstep_upd2x(P, Z, V, Q, beta, x, alpha, s, desc_a) result(handled)
    type(psb_d_multivect_type), intent(inout) :: P, Z, V, Q
    real(psb_dpk_), intent(in)                :: beta(:, :), alpha(:)
    type(psb_d_vect_type), intent(inout)      :: x
    integer(psb_ipk_), intent(in)             :: s
    type(psb_desc_type), intent(in)           :: desc_a
    logical :: handled

    integer(c_int) :: info
    real(c_double) :: beta_c(s*s), alpha_c(s)

    handled = .false.
    if((s < 1) .or. (s > sstep_maxs)) return
    if((size(beta, 1) /= s) .or. (size(beta, 2) /= s) .or. (size(alpha) /= s)) return
    beta_c  = reshape(beta, [s*s])
    alpha_c = alpha
    select type(pv => P%v)
    type is(psb_d_multivect_cuda)
      select type(zv => Z%v)
      type is(psb_d_multivect_cuda)
        select type(vv => V%v)
        type is(psb_d_multivect_cuda)
          select type(qv => Q%v)
          type is(psb_d_multivect_cuda)
            select type(xv => x%v)
            type is(psb_d_vect_cuda)
              if(pv%is_host()) call pv%sync()
              if(zv%is_host()) call zv%sync()
              if(vv%is_host()) call vv%sync()
              if(qv%is_host()) call qv%sync()
              if(xv%is_host()) call xv%sync()
              info = psi_cuda_d_sstep_upd2x(pv%deviceVect, zv%deviceVect, vv%deviceVect, &
                   & qv%deviceVect, beta_c, xv%deviceVect, alpha_c, s, desc_a%get_local_rows())
              if(info == 0) then
                call zv%set_dev()
                call qv%set_dev()
                call xv%set_dev()
                handled = .true.
              end if
            end select
          end select
        end select
      end select
    end select
  end function psb_d_cuda_sstep_upd2x

  ! r = r - V*alpha
  function psb_d_cuda_sstep_r(V, alpha, r, s, desc_a) result(handled)
    type(psb_d_multivect_type), intent(inout) :: V
    real(psb_dpk_), intent(in)                :: alpha(:)
    type(psb_d_vect_type), intent(inout)      :: r
    integer(psb_ipk_), intent(in)             :: s
    type(psb_desc_type), intent(in)           :: desc_a
    logical :: handled

    integer(c_int) :: info
    real(c_double) :: alpha_c(s)

    handled = .false.
    if((s < 1) .or. (s > sstep_maxs)) return
    if(size(alpha) /= s) return
    alpha_c = alpha
    select type(vv => V%v)
    type is(psb_d_multivect_cuda)
      select type(rv => r%v)
      type is(psb_d_vect_cuda)
        if(vv%is_host()) call vv%sync()
        if(rv%is_host()) call rv%sync()
        info = psi_cuda_d_sstep_r(vv%deviceVect, alpha_c, rv%deviceVect, s, desc_a%get_local_rows())
        if(info == 0) then
          call rv%set_dev()
          handled = .true.
        end if
      end select
    end select
  end function psb_d_cuda_sstep_r

end module psb_d_cuda_sstep_mod
