module psb_zlinsolve_cbind_mod

  use psb_base_linsolve_cbind_mod

contains 

  function  psb_c_zkrylov(methd,&
       & ah,ph,bh,xh,cdh,options) bind(c) result(res)
    use psb_base_mod
    use psb_prec_mod
    use psb_linsolve_mod
    use psb_objhandle_mod
    use psb_prec_cbind_mod
    use psb_base_string_cbind_mod
    implicit none 
    integer(psb_c_ipk_)      :: res
    type(psb_c_zspmat)    :: ah
    type(psb_c_descriptor)  :: cdh
    type(psb_c_zprec)     :: ph
    type(psb_c_zvector)   :: bh,xh
    character(c_char)       :: methd(*)
    type(solveroptions)     :: options

    res= psb_c_zkrylov_opt(methd, ah, ph, bh, xh, options%eps,cdh,  &
         & itmax=options%itmax, iter=options%iter,&
         & itrace=options%itrace, istop=options%istop,&
         & irst=options%irst, err=options%err, s1=options%s1,s2=options%s2)
    
  end function psb_c_zkrylov


  function  psb_c_zkrylov_opt(methd,&
       & ah,ph,bh,xh,eps,cdh,itmax,iter,&
       & err,itrace,irst,istop,s1,s2) bind(c) result(res)
    use psb_base_mod
    use psb_error_mod
    use psb_prec_mod
    use psb_linsolve_mod
    use psb_objhandle_mod
    use psb_prec_cbind_mod
    use psb_base_string_cbind_mod
    implicit none 
    integer(psb_c_ipk_)      :: res
    type(psb_c_zspmat)    :: ah
    type(psb_c_descriptor)  :: cdh
    type(psb_c_zprec)       :: ph
    type(psb_c_zvector)     :: bh,xh
    integer(psb_c_ipk_), value :: itmax,itrace,irst,istop
    real(c_double), value :: eps
    integer(psb_c_ipk_)    :: iter
    real(c_double)        :: err
    character(c_char)       :: methd(*)
    type(psb_c_object_type) ::  s1,s2

    type(psb_desc_type), pointer   :: descp
    type(psb_zspmat_type), pointer :: ap
    type(psb_zprec_type), pointer  :: precp
    type(psb_z_vect_type), pointer :: xp, bp, s1p, s2p

    integer(psb_c_ipk_)  :: info,fitmax,fitrace,first,fistop,fiter,err_act
    character(len=20)   :: fmethd
    real(psb_dpk_)       :: feps,ferr

    res = -1
    if (c_associated(cdh%item)) then 
      call c_f_pointer(cdh%item,descp)
    else
      return 
    end if
    if (c_associated(xh%item)) then 
      call c_f_pointer(xh%item,xp)
    else
      return 
    end if
    if (c_associated(bh%item)) then 
      call c_f_pointer(bh%item,bp)
    else
      return 
    end if
    if (c_associated(ah%item)) then 
      call c_f_pointer(ah%item,ap)
    else
      return 
    end if
    if (c_associated(ph%item)) then 
      call c_f_pointer(ph%item,precp)
    else
      return 
    end if
    if (c_associated(s1%item)) then 
      call c_f_pointer(s1%item,s1p)
    else
      nullify(s1p)
    end if
    if (c_associated(s2%item)) then 
      call c_f_pointer(s2%item,s2p)
    else
      nullify(s2p)
    end if

    
    call psb_stringc2f(methd,fmethd)
    feps    = eps
    fitmax  = itmax
    fitrace = itrace
    first   = irst
    fistop  = istop
    err_act = psb_act_abort_
    if (psb_errstatus_fatal()) call psb_error_handler(err_act)
    if (associated(s1p).and.associated(s2p)) then 
      call psb_krylov(fmethd, ap, precp, bp, xp, feps, &
           & descp, info,&
           & itmax=fitmax,iter=fiter,itrace=fitrace,istop=fistop,&
           & irst=first, err=ferr,s1=s1p,s2=s2p)
    else if  (associated(s1p)) then
      call psb_krylov(fmethd, ap, precp, bp, xp, feps, &
           & descp, info,&
           & itmax=fitmax,iter=fiter,itrace=fitrace,istop=fistop,&
           & irst=first, err=ferr,s1=s1p)
    else  if (associated(s2p)) then
      call psb_krylov(fmethd, ap, precp, bp, xp, feps, &
           & descp, info,&
           & itmax=fitmax,iter=fiter,itrace=fitrace,istop=fistop,&
           & irst=first, err=ferr,s2=s2p)
    else
      call psb_krylov(fmethd, ap, precp, bp, xp, feps, &
           & descp, info,&
           & itmax=fitmax,iter=fiter,itrace=fitrace,istop=fistop,&
           & irst=first, err=ferr)
    end if
    iter = fiter
    err  = ferr
    res = info
    if (psb_errstatus_fatal()) call psb_error_handler(err_act)
    
  end function psb_c_zkrylov_opt

  function  psb_c_zrichardson(ah,ph,bh,xh,cdh,options) bind(c) result(res)
    use psb_base_mod
    use psb_prec_mod
    use psb_linsolve_mod
    use psb_objhandle_mod
    use psb_prec_cbind_mod
    use psb_base_string_cbind_mod
    implicit none 
    integer(psb_c_ipk_)      :: res
    type(psb_c_zspmat)    :: ah
    type(psb_c_descriptor)  :: cdh
    type(psb_c_zprec)     :: ph
    type(psb_c_zvector)   :: bh,xh
    type(solveroptions)     :: options

    res= psb_c_zrichardson_opt(ah, ph, bh, xh, options%eps,cdh,  &
         & itmax=options%itmax, iter=options%iter,&
         & itrace=options%itrace, istop=options%istop,&
         & irst=options%irst, err=options%err)
    
  end function psb_c_zrichardson


  function  psb_c_zrichardson_opt(ah,ph,bh,xh,eps,cdh,&
       & itmax,iter,err,itrace,irst,istop) bind(c) result(res)
    use psb_base_mod
    use psb_prec_mod
    use psb_linsolve_mod
    use psb_objhandle_mod
    use psb_prec_cbind_mod
    use psb_base_string_cbind_mod
    implicit none 
    integer(psb_c_ipk_)      :: res
    type(psb_c_zspmat)    :: ah
    type(psb_c_descriptor)  :: cdh
    type(psb_c_zprec)       :: ph
    type(psb_c_zvector)     :: bh,xh
    integer(psb_c_ipk_), value :: itmax,itrace,irst,istop
    real(c_double), value :: eps
    integer(psb_c_ipk_)    :: iter
    real(c_double)        :: err
    type(psb_desc_type), pointer   :: descp
    type(psb_zspmat_type), pointer :: ap
    type(psb_zprec_type), pointer  :: precp
    type(psb_z_vect_type), pointer :: xp, bp

    integer(psb_c_ipk_)  :: info,fitmax,fitrace,first,fistop,fiter
    character(len=20)   :: fmethd
    real(psb_dpk_)       :: feps,ferr

    res = -1
    if (c_associated(cdh%item)) then 
      call c_f_pointer(cdh%item,descp)
    else
      return 
    end if
    if (c_associated(xh%item)) then 
      call c_f_pointer(xh%item,xp)
    else
      return 
    end if
    if (c_associated(bh%item)) then 
      call c_f_pointer(bh%item,bp)
    else
      return 
    end if
    if (c_associated(ah%item)) then 
      call c_f_pointer(ah%item,ap)
    else
      return 
    end if
    if (c_associated(ph%item)) then 
      call c_f_pointer(ph%item,precp)
    else
      return 
    end if

    feps    = eps
    fitmax  = itmax
    fitrace = itrace
    first   = irst
    fistop  = istop

    call psb_zrichardson_vect(ap, precp, bp, xp, feps, &
         & descp, info,&
         & itmax=fitmax,iter=fiter,itrace=fitrace,istop=fistop,&
         & err=ferr)
    iter = fiter
    err  = ferr
    res = info
    
  end function psb_c_zrichardson_opt

end module psb_zlinsolve_cbind_mod
