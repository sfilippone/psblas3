!
! Fused device kernels for the s-step CG (sStepCv2), z version.
! Each function returns .true. when the operation was done on the device.
! On .false. nothing has been changed and the caller must take the generic
! path (vectors not of the CUDA types, s too large, or a device error).
!
module psb_z_cuda_sstep_mod
  use iso_c_binding
  use psb_base_mod
  use psb_z_cuda_vect_mod
  use psb_z_cuda_multivect_mod
  implicit none

  private
  public :: psb_z_cuda_sstep_gram, psb_z_cuda_sstep_upd2, psb_z_cuda_sstep_xr, &
       & psb_z_cuda_sstep_upd2x, psb_z_cuda_sstep_r

  ! Largest s supported by the kernels (SSTEP_MAX_S in psi_cuda_sstep.cuh)
  integer(psb_ipk_), parameter :: sstep_max_s = 16

  interface
    function psi_cuda_z_sstep_gram(P, Z, r, Q, s, num_rows, gram_local) &
         & result(status) bind(c, name='psi_cuda_z_sstep_gram')
      import
      type(c_ptr), value    :: P, Z, r, Q
      integer(c_int), value :: s, num_rows
      complex(c_double_complex)        :: gram_local(*)
      integer(c_int)        :: status
    end function psi_cuda_z_sstep_gram

    function psi_cuda_z_sstep_upd2(P, Z, V, Q, beta, s, num_rows) &
         & result(status) bind(c, name='psi_cuda_z_sstep_upd2')
      import
      type(c_ptr), value    :: P, Z, V, Q
      complex(c_double_complex)        :: beta(*)
      integer(c_int), value :: s, num_rows
      integer(c_int)        :: status
    end function psi_cuda_z_sstep_upd2

    function psi_cuda_z_sstep_upd2x(P, Z, V, Q, beta, x, alpha, s, num_rows) &
         & result(status) bind(c, name='psi_cuda_z_sstep_upd2x')
      import
      type(c_ptr), value    :: P, Z, V, Q, x
      complex(c_double_complex)        :: beta(*), alpha(*)
      integer(c_int), value :: s, num_rows
      integer(c_int)        :: status
    end function psi_cuda_z_sstep_upd2x

    function psi_cuda_z_sstep_r(V, alpha, r, s, num_rows) &
         & result(status) bind(c, name='psi_cuda_z_sstep_r')
      import
      type(c_ptr), value    :: V, r
      complex(c_double_complex)        :: alpha(*)
      integer(c_int), value :: s, num_rows
      integer(c_int)        :: status
    end function psi_cuda_z_sstep_r

    function psi_cuda_z_sstep_xr(P, V, alpha, x, r, s, num_rows) &
         & result(status) bind(c, name='psi_cuda_z_sstep_xr')
      import
      type(c_ptr), value    :: P, V, x, r
      complex(c_double_complex)        :: alpha(*)
      integer(c_int), value :: s, num_rows
      integer(c_int)        :: status
    end function psi_cuda_z_sstep_xr
  end interface

contains

  ! gram_local(s, 2*s+2) on output holds the local values
  !   gram_local(i, j)     = P_i . Q_j,  gram_local(i, s+j)   = Z_i . Q_j,
  !   gram_local(i, 2*s+1) = Z_i . r,    gram_local(1, 2*s+2) = r . r,
  ! and zero elsewhere. For the complex types the left operand of each
  ! product is conjugated, as in psb_gedots.
  function psb_z_cuda_sstep_gram(P, Z, r, Q, s, desc_a, gram_local) result(handled)
    type(psb_z_multivect_type), intent(inout) :: P, Z, Q
    type(psb_z_vect_type), intent(inout)      :: r
    integer(psb_ipk_), intent(in)             :: s
    type(psb_desc_type), intent(in)           :: desc_a
    complex(psb_dpk_), intent(inout)             :: gram_local(:, :)
    logical :: handled

    integer(c_int) :: status

    handled = .false.
    if((s < 1) .or. (s > sstep_max_s)) return
    if((size(gram_local, 1) /= s) .or. (size(gram_local, 2) < 2*s + 2)) return
    select type(device_P => P%v)
    type is(psb_z_multivect_cuda)
      select type(device_Z => Z%v)
      type is(psb_z_multivect_cuda)
        select type(device_Q => Q%v)
        type is(psb_z_multivect_cuda)
          select type(device_r => r%v)
          type is(psb_z_vect_cuda)
            if(device_P%is_host()) call device_P%sync()
            if(device_Z%is_host()) call device_Z%sync()
            if(device_Q%is_host()) call device_Q%sync()
            if(device_r%is_host()) call device_r%sync()
            status = psi_cuda_z_sstep_gram(device_P%deviceVect, device_Z%deviceVect, device_r%deviceVect, &
                 & device_Q%deviceVect, s, desc_a%get_local_rows(), gram_local)
            handled = (status == 0)
          end select
        end select
      end select
    end select
  end function psb_z_cuda_sstep_gram

  ! Z = Z + P*beta and Q = Q + V*beta
  function psb_z_cuda_sstep_upd2(P, Z, V, Q, beta, s, desc_a) result(handled)
    type(psb_z_multivect_type), intent(inout) :: P, Z, V, Q
    complex(psb_dpk_), intent(in)                :: beta(:, :)
    integer(psb_ipk_), intent(in)             :: s
    type(psb_desc_type), intent(in)           :: desc_a
    logical :: handled

    integer(c_int) :: status
    complex(c_double_complex) :: beta_column_major(s*s)

    handled = .false.
    if((s < 1) .or. (s > sstep_max_s)) return
    if((size(beta, 1) /= s) .or. (size(beta, 2) /= s)) return
    beta_column_major = reshape(beta, [s*s])
    select type(device_P => P%v)
    type is(psb_z_multivect_cuda)
      select type(device_Z => Z%v)
      type is(psb_z_multivect_cuda)
        select type(device_V => V%v)
        type is(psb_z_multivect_cuda)
          select type(device_Q => Q%v)
          type is(psb_z_multivect_cuda)
            if(device_P%is_host()) call device_P%sync()
            if(device_Z%is_host()) call device_Z%sync()
            if(device_V%is_host()) call device_V%sync()
            if(device_Q%is_host()) call device_Q%sync()
            status = psi_cuda_z_sstep_upd2(device_P%deviceVect, device_Z%deviceVect, device_V%deviceVect, &
                 & device_Q%deviceVect, beta_column_major, s, desc_a%get_local_rows())
            if(status == 0) then
              call device_Z%set_dev()
              call device_Q%set_dev()
              handled = .true.
            end if
          end select
        end select
      end select
    end select
  end function psb_z_cuda_sstep_upd2

  ! x = x + P*alpha and r = r - V*alpha
  function psb_z_cuda_sstep_xr(P, V, alpha, x, r, s, desc_a) result(handled)
    type(psb_z_multivect_type), intent(inout) :: P, V
    complex(psb_dpk_), intent(in)                :: alpha(:)
    type(psb_z_vect_type), intent(inout)      :: x, r
    integer(psb_ipk_), intent(in)             :: s
    type(psb_desc_type), intent(in)           :: desc_a
    logical :: handled

    integer(c_int) :: status
    complex(c_double_complex) :: alpha_values(s)

    handled = .false.
    if((s < 1) .or. (s > sstep_max_s)) return
    if(size(alpha) /= s) return
    alpha_values = alpha
    select type(device_P => P%v)
    type is(psb_z_multivect_cuda)
      select type(device_V => V%v)
      type is(psb_z_multivect_cuda)
        select type(device_x => x%v)
        type is(psb_z_vect_cuda)
          select type(device_r => r%v)
          type is(psb_z_vect_cuda)
            if(device_P%is_host()) call device_P%sync()
            if(device_V%is_host()) call device_V%sync()
            if(device_x%is_host()) call device_x%sync()
            if(device_r%is_host()) call device_r%sync()
            status = psi_cuda_z_sstep_xr(device_P%deviceVect, device_V%deviceVect, alpha_values, &
                 & device_x%deviceVect, device_r%deviceVect, s, desc_a%get_local_rows())
            if(status == 0) then
              call device_x%set_dev()
              call device_r%set_dev()
              handled = .true.
            end if
          end select
        end select
      end select
    end select
  end function psb_z_cuda_sstep_xr

  ! Z = Z + P*beta, Q = Q + V*beta and x = x + P*alpha (P read once)
  function psb_z_cuda_sstep_upd2x(P, Z, V, Q, beta, x, alpha, s, desc_a) result(handled)
    type(psb_z_multivect_type), intent(inout) :: P, Z, V, Q
    complex(psb_dpk_), intent(in)                :: beta(:, :), alpha(:)
    type(psb_z_vect_type), intent(inout)      :: x
    integer(psb_ipk_), intent(in)             :: s
    type(psb_desc_type), intent(in)           :: desc_a
    logical :: handled

    integer(c_int) :: status
    complex(c_double_complex) :: beta_column_major(s*s), alpha_values(s)

    handled = .false.
    if((s < 1) .or. (s > sstep_max_s)) return
    if((size(beta, 1) /= s) .or. (size(beta, 2) /= s) .or. (size(alpha) /= s)) return
    beta_column_major = reshape(beta, [s*s])
    alpha_values      = alpha
    select type(device_P => P%v)
    type is(psb_z_multivect_cuda)
      select type(device_Z => Z%v)
      type is(psb_z_multivect_cuda)
        select type(device_V => V%v)
        type is(psb_z_multivect_cuda)
          select type(device_Q => Q%v)
          type is(psb_z_multivect_cuda)
            select type(device_x => x%v)
            type is(psb_z_vect_cuda)
              if(device_P%is_host()) call device_P%sync()
              if(device_Z%is_host()) call device_Z%sync()
              if(device_V%is_host()) call device_V%sync()
              if(device_Q%is_host()) call device_Q%sync()
              if(device_x%is_host()) call device_x%sync()
              status = psi_cuda_z_sstep_upd2x(device_P%deviceVect, device_Z%deviceVect, device_V%deviceVect, &
                   & device_Q%deviceVect, beta_column_major, device_x%deviceVect, alpha_values, s, &
                   & desc_a%get_local_rows())
              if(status == 0) then
                call device_Z%set_dev()
                call device_Q%set_dev()
                call device_x%set_dev()
                handled = .true.
              end if
            end select
          end select
        end select
      end select
    end select
  end function psb_z_cuda_sstep_upd2x

  ! r = r - V*alpha
  function psb_z_cuda_sstep_r(V, alpha, r, s, desc_a) result(handled)
    type(psb_z_multivect_type), intent(inout) :: V
    complex(psb_dpk_), intent(in)                :: alpha(:)
    type(psb_z_vect_type), intent(inout)      :: r
    integer(psb_ipk_), intent(in)             :: s
    type(psb_desc_type), intent(in)           :: desc_a
    logical :: handled

    integer(c_int) :: status
    complex(c_double_complex) :: alpha_values(s)

    handled = .false.
    if((s < 1) .or. (s > sstep_max_s)) return
    if(size(alpha) /= s) return
    alpha_values = alpha
    select type(device_V => V%v)
    type is(psb_z_multivect_cuda)
      select type(device_r => r%v)
      type is(psb_z_vect_cuda)
        if(device_V%is_host()) call device_V%sync()
        if(device_r%is_host()) call device_r%sync()
        status = psi_cuda_z_sstep_r(device_V%deviceVect, alpha_values, device_r%deviceVect, s, &
             & desc_a%get_local_rows())
        if(status == 0) then
          call device_r%set_dev()
          handled = .true.
        end if
      end select
    end select
  end function psb_z_cuda_sstep_r

end module psb_z_cuda_sstep_mod
