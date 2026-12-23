dnl $Id$

dnl
dnl Michele Martone's proposal for a transition towards the GNU build system for the PSBLAS library
dnl

dnl Process this file with autoconf to produce a configure script.
dnl
dnl usage : aclocal -I config/ && autoconf && ./configure && make 

dnl then  : VAR=VAL ./configure

dnl In some configurations (AIX) the next line is needed:
dnl MPIFC=mpxlf95 ./configure

dnl then  : ./configure VAR=VAL 
dnl then  : ./configure --help=short
dnl then  : ./configure --help

dnl the PSBLAS modules get this task difficult to accomplish!
dnl SEE  : --module-path --include-path

dnl NOTE : There is no cross compilation support.



###############################################################################
###############################################################################
# 
#  This script is used by the PSBLAS to determine the compilers, linkers, and
# libraries to build its libraries executable code.
#  Its behaviour is driven on the compiler it finds or it is dictated to work
# with.
#
###############################################################################
###############################################################################

# NOTE: the literal for version (the second argument to AC_INIT should be a literal!)
AC_INIT([PSBLAS],3.9.0, [https://github.com/sfilippone/psblas3/issues])

# VERSION is the file containing the PSBLAS version code
# FIXME
psblas_cv_version="3.9.0"

# A sample source file
AC_CONFIG_SRCDIR([base/modules/psb_base_mod.f90])
dnl AC_CONFIG_AUX_DIR(config)

# Our custom M4 macros are in the 'config' directory
AC_CONFIG_MACRO_DIR([config])
AC_MSG_NOTICE([
--------------------------------------------------------------------------------
	Welcome to the $PACKAGE_NAME $psblas_cv_version configure Script.

	This creates Make.inc, but if you read carefully the
	documentation, you can make your own by hand for your needs.

	Be sure to specify the library paths of your interest. Examples:
        ./configure --with-libs=-L/some/directory/LIB  <- will append to LIBS
        FC=mpif90 CC=mpicc ./configure           <- will force FC,CC

	See ./configure --help=short fore more info.
--------------------------------------------------------------------------------
		])
###############################################################################
# Compilers detection: FC,CC should be set, if found.
###############################################################################
#
# Installation. 
#
#
AC_PROG_INSTALL
INSTALL="${INSTALL} -p"
AC_MSG_CHECKING([where to install])
case $prefix in  
   \/* )   eval "INSTALL_DIR=$prefix";;
   * ) eval "INSTALL_DIR=/usr/local/psblas";;
esac
case $libdir in 
   \/* )   eval "INSTALL_LIBDIR=$libdir";;
   * ) eval "INSTALL_LIBDIR=$INSTALL_DIR/lib";;
esac
case $includedir in 
   \/* )   eval "INSTALL_INCLUDEDIR=$includedir";;
   * ) eval "INSTALL_INCLUDEDIR=$INSTALL_DIR/include";;
esac
case $docsdir in 
   \/* )   eval "INSTALL_DOCSDIR=$docsdir";;
   * ) eval "INSTALL_DOCSDIR=$INSTALL_DIR/docs";;
esac
case $samplesdir in 
   \/* )   eval "INSTALL_SAMPLESDIR=$samplesdir";;
   * ) eval "INSTALL_SAMPLESDIR=$INSTALL_DIR/samples";;
esac
INSTALL_MODULESDIR=$INSTALL_DIR/modules
AC_MSG_RESULT([$INSTALL_DIR $INSTALL_INCLUDEDIR $INSTALL_MODULESDIR $INSTALL_LIBDIR $INSTALL_DOCSDIR $INSTALL_SAMPLESDIR])

dnl
dnl We set our own FC flags, ignore those from AC_PROG_FC but not those from the
dnl environment variable. Same for C
dnl 
save_FCFLAGS="$FCFLAGS";
AC_PROG_FC([ftn xlf2003_r xlf2003 xlf95_r xlf95 xlf90 xlf pgf95 pgf90 flang ifx ifort ifc  nagfor gfortran nvfortran])
FCFLAGS="$save_FCFLAGS";
save_CFLAGS="$CFLAGS";
AC_PROG_CC([xlc pgcc clang icx icc gcc cc ])
if test "x$ac_cv_prog_cc_stdc" == "xno" ; then
   AC_MSG_ERROR([Problem : Need a C99 compiler ! ])
else
   C99OPT="$ac_cv_prog_cc_stdc";
fi	
CFLAGS="$save_CFLAGS";
AC_PROG_CXX([CC xlc++  clang++ icpx icpc g++])

dnl AC_PROG_F90 doesn't exist, at the time of writing this !
dnl AC_PROG_F90

# Sanity checks, although redundant (useful when debugging this configure.ac)!
if test "X$FC" == "X" ; then
	AC_MSG_ERROR([Problem : No Fortran compiler specified nor found!])
fi

if test "X$CC" == "X" ; then
	AC_MSG_ERROR([Problem : No C compiler specified nor found!])
fi

 

###############################################################################
#			Suitable MPI compilers detection
###############################################################################
# Note: Someday we will contemplate a fake MPI - configured version of PSBLAS
###############################################################################
# First check whether the user required our serial (fake) mpi.
PAC_ARG_SERIAL_MPI

#Note : we miss the name of the Intel C compiler
if test x"$pac_cv_serial_mpi" == x"yes" ; then
   FAKEMPI="psb_fakempi.o";
   MPIFC="$FC";
   MPICC="$CC";
   MPICXX="$CXX";
   CSERIALMPI="#define PSB_SERIAL_MPI"
else 
AC_LANG([C])
if test "X$MPICC" = "X" ; then
    # This is our MPICC compiler preference: it will override ACX_MPI's first try.
    AC_CHECK_PROGS([MPICC],[mpxlc mpiicx mpiicc mpcc mpicc cc])
else
    AC_MSG_NOTICE([test with $MPICC])
fi
ACX_MPI([], [AC_MSG_ERROR([[Cannot find any suitable MPI implementation for C]])])

AC_LANG([C++])
if test "X$MPICXX" = "X" ; then
    # This is our MPICC compiler preference: it will override ACX_MPI's first try.
    AC_CHECK_PROGS([MPICXX],[mpxlc++ mpiicpx mpiicpc  mpicxx])
fi
ACX_MPI([], [AC_MSG_ERROR([[Cannot find any suitable MPI implementation for C++]])])
AC_LANG([Fortran])

if test "X$MPIFC" = "X" ; then
    # This is our MPIFC compiler preference: it will override ACX_MPI's first try.
    AC_CHECK_PROGS([MPIFC],[mpxlf2003_r mpxlf2003 mpxlf95_r mpxlf90 mpiifx mpiifort mpf95 mpf90 mpifort mpif95 mpif90 ftn ])
fi

ACX_MPI([], [AC_MSG_ERROR([[Cannot find any suitable MPI implementation for Fortran]])])

FC="$MPIFC" ;
CC="$MPICC";
CXX="$MPICXX";
fi

AC_LANG([C])

dnl Now on, MPIFC should be set, and MPICC

###############################################################################
# Sanity checks, although redundant (useful when debugging this configure.ac)!
###############################################################################

if test "X$MPIFC" == "X" ; then
	AC_MSG_ERROR([Problem : No MPI Fortran compiler specified nor found!])
fi

if test "X$MPICC" == "X" ; then
	AC_MSG_ERROR([Problem : No MPI C compiler specified nor found!])
fi

###############################################################################
# 			FLAGS and LIBS user customization
###############################################################################

dnl NOTE : no spaces before the comma, and no brackets before the second argument!
PAC_ARG_WITH_FLAGS(ccopt,CCOPT)
PAC_ARG_WITH_FLAGS(cxxopt,CXXOPT)
PAC_ARG_WITH_FLAGS(fcopt,FCOPT)
PAC_ARG_WITH_FLAGS(extra-opt,EXTRA_OPT)
PAC_ARG_WITH_LIBS
PAC_ARG_WITH_FLAGS(clibs,CLIBS)
PAC_ARG_WITH_FLAGS(flibs,FLIBS)
PAC_ARG_WITH_FLAGS(extra-nvcc,EXTRA_NVCC)

dnl candidates for removal:
PAC_ARG_WITH_FLAGS(library-path,LIBRARYPATH)
PAC_ARG_WITH_FLAGS(include-path,INCLUDEPATH)
PAC_ARG_WITH_FLAGS(module-path,MODULE_PATH)

# we just gave the user the chance to append values to these variables



dnl  Library oriented Autotools facilities (we don't care about this for now)

AC_PROG_RANLIB

AM_INIT_AUTOMAKE
dnl Specify required version of autoconf.
AC_PREREQ(2.59)


###############################################################################
#	Compiler identification (sadly, it is necessary)
###############################################################################
psblas_cv_fc=""

dnl Do we use gfortran & co ? Compiler identification.
dnl NOTE : in /autoconf/autoconf/fortran.m4 there are plenty of better tests!

PAC_CHECK_HAVE_GFORTRAN(
	[psblas_cv_fc="gcc"],
)

PAC_CHECK_HAVE_FLANG(
	[psblas_cv_fc="flang"],
)

PAC_CHECK_HAVE_CRAYFTN(
	[psblas_cv_fc="cray"],
)

PAC_CHECK_HAVE_NVIDIA(
	[psblas_cv_fc="nvidia"],
)

if test x"$psblas_cv_fc" == "x" ; then
 if eval "$MPIFC -qversion 2>&1 | grep XL 2>/dev/null" ; then
	psblas_cv_fc="xlf";
	# Some configurations of the XLF want "-WF," prepended to -D.. flags.
	# TODO : discover the exact conditions when the usage of -WF is needed.
	psblas_cv_define_prepend="-WF,"
        if eval "$MPIFC -qversion 2>&1 | grep -e\"Version: 10\.\" 2>/dev/null"; then
        	FDEFINES="$psblas_cv_define_prepend-DPSB_CMP_XLF_10 $FDEFINES";		  sed -e's/([0-9]*).*/$1/p'
        fi

 # Note : there could be problems with old xlf compiler versions ( <10.1 )
 # since (as far as it is known to us) -WF, is not used in earlier versions.
 # More problems could be undocumented yet.
 elif eval "$MPIFC -V  2>&1 | grep Sun 2>/dev/null" ; then
   # Sun compiler detection
   
   psblas_cv_fc="sun";
 elif eval "$MPIFC --version  2>&1 | grep flang-new 2>&1 1>/dev/null" ; then
   # LLVM compiler
   psblas_cv_fc="flang-new";
   psblas_flang_version=`flang-new --version |grep flang| sed -e 's/^ *flang.* version *//gi'`;
   psblas_flang_shv=`flang-new --version |grep flang| sed -e 's/^ *flang.* version *//gi' | sed -e's/\./ /g' | awk '{print $1}'`;
   psblas_cv_define_prepend="";
   FDEFINES="$psblas_cv_define_prepend-DPSB_CMP_FLANG $FDEFINES"
   psblas_shvs=`echo $psblas_flang_shv|sed -e's/[^0-9]*//g'`;
   if test x"$psblas_shvs" != x""; then
     AC_MSG_NOTICE([[Running  with LLVM $psblas_flang_version  ($psblas_flang_shv).  ]])
     if (( $psblas_flang_shv < 20 )) ;   then	 
        AC_MSG_ERROR([[The minimum supported LLVM version is version 20, bailing out. ]])
     else
        psblas_cv_fc="flang";
     fi
   else
     AC_MSG_ERROR([[Unrecognized LLVM version. The minimum supported LLVM version is version 20, bailing out. ]])
   fi  
 elif eval "$MPIFC --version  2>&1 | grep flang 2>&1 1>/dev/null" ; then
   # LLVM compiler
   psblas_flang_version=`flang --version |grep flang| sed -e 's/^ *flang.* version *//gi'`;
   psblas_flang_shv=`flang --version |grep flang| sed -e 's/^ *flang.* version *//gi' | sed -e's/\./ /g' | awk '{print $1}'`;
   psblas_cv_fc="flang";
   psblas_cv_define_prepend="";
   FDEFINES="$psblas_cv_define_prepend-DPSB_CMP_FLANG $FDEFINES"
   psblas_shvs=`echo $psblas_flang_shv|sed -e's/[^0-9]*//g'`;
   if test x"$psblas_shvs" != x""; then
     AC_MSG_NOTICE([[Running  with LLVM $psblas_flang_version  ($psblas_flang_shv).  ]])
     if (( $psblas_flang_shv < 20 )) ;   then	 
        AC_MSG_ERROR([[The minimum supported LLVM version is version 20, bailing out. ]])
     fi
   else
     AC_MSG_ERROR([[Unrecognized LLVM version. The minimum supported LLVM version is version 20, bailing out. ]])
   fi  
 elif eval "$MPIFC -V 2>&1 | grep Intel.*Fortran.*Compiler 2>/dev/null" ; then
   # Intel compiler identification
   FDEFINES="$psblas_cv_define_prepend-DPSB_CMP_INTEL $FDEFINES"
   psblas_cv_fc="ifc";
 elif eval "$MPIFC -V 2>&1 | grep -e "NVIDIA Compilers and Tools" 2>/dev/null" ; then
   # NVIDIA
   FDEFINES="$psblas_cv_define_prepend-DPSB_CMP_NVIDIA $FDEFINES"
   psblas_cv_fc="nvidia";
 elif eval "$MPIFC -v  2>&1 | grep NAG 2>/dev/null" ; then
   psblas_cv_fc="nag";
   FC="$MPIFC";
 else
   psblas_cv_fc="";
  # unsupported MPI Fortran compiler
     AC_MSG_NOTICE([[Unknown Fortran compiler, proceeding with fingers crossed !]])
 fi
fi
if test "X$psblas_cv_fc" == "Xgcc" ; then
PAC_HAVE_MODERN_GFORTRAN(
	[],
        [AC_MSG_ERROR([Bailing out.])]
)
fi

###############################################################################
#	Linking, symbol mangling, and misc tests
###############################################################################
AC_LANG([Fortran])
__AC_FC_NAME_MANGLING
if test "X$psblas_cv_fc" == X"pg" ; then
   FC=$save_FC
fi
AC_LANG([C])
dnl AC_MSG_NOTICE([Fortran name mangling: $ac_cv_fc_mangling])
[pac_fc_case=${ac_cv_fc_mangling%%,*}]
[pac_fc_under=${ac_cv_fc_mangling#*,}]
[pac_fc_sec_under=${pac_fc_under#*,}]
[pac_fc_sec_under=${pac_fc_sec_under# }]
[pac_fc_under=${pac_fc_under%%,*}]
[pac_fc_under=${pac_fc_under# }]
dnl AC_MSG_CHECKING([defines for C/Fortran name interfaces])
dnl if test "x$pac_fc_case" == "xlower case"; then
dnl    if test "x$pac_fc_under" == "xunderscore"; then
dnl       if test "x$pac_fc_sec_under" == "xno extra underscore"; then 
dnl           pac_f_c_names="-DLowerUnderscore"
dnl       elif test "x$pac_fc_sec_under" == "xextra underscore"; then
dnl           pac_f_c_names="-DLowerDoubleUnderscore"
dnl       else
dnl           pac_f_c_names="-DUNKNOWN"
dnl dnl  AC_MSG_NOTICE([Fortran name mangling extra underscore unknown case])	
dnl       fi
dnl    elif test "x$pac_fc_under" == "xno underscore"; then
dnl       pac_f_c_names="-DLowerCase"
dnl    else		       
dnl       pac_f_c_names="-DUNKNOWN"
dnl dnl  AC_MSG_NOTICE([Fortran name mangling underscore unknown case])	
dnl    fi
dnl elif test "x$pac_fc_case" == "xupper case"; then
dnl    if test "x$pac_fc_under" == "xunderscore"; then
dnl       if test "x$pac_fc_sec_under" == "xno extra underscore"; then 
dnl           pac_f_c_names="-DUpperUnderscore"
dnl       elif test "x$pac_fc_sec_under" == "xextra underscore"; then
dnl           pac_f_c_names="-DUpperDoubleUnderscore"
dnl       else
dnl           pac_f_c_names="-DUNKNOWN"
dnl dnl  AC_MSG_NOTICE([Fortran name mangling extra underscore unknown case])	
dnl       fi
dnl    elif test "x$pac_fc_under" == "xno underscore"; then
dnl       pac_f_c_names="-DUpperCase"
dnl    else		       
dnl       pac_f_c_names="-DUNKNOWN"
dnl dnl  AC_MSG_NOTICE([Fortran name mangling underscore unknown case])	
dnl    fi
dnl dnl  AC_MSG_NOTICE([Fortran name mangling UPPERCASE not handled])	
dnl else
dnl    pac_f_c_names="-DUNKNOWN"   
dnl dnl   AC_MSG_NOTICE([Fortran name mangling unknown case])	
dnl fi
dnl CDEFINES="$pac_f_c_names $CDEFINES"

AC_MSG_RESULT([ $pac_f_c_names ])

###############################################################################
# 			Make.inc generation logic
###############################################################################
# Honor CFLAGS if they were specified explicitly, but --with-ccopt take precedence
if test "X$CCOPT" == "X" ; then
  CCOPT="$CFLAGS";
fi	
if test "X$CCOPT" == "X" ; then
 if test "X$psblas_cv_fc" == "Xgcc" ; then
 # note that no space should be placed around the equality symbol in assignements
 # Note : 'native' is valid _only_ on GCC/x86  (32/64 bits)
   CCOPT="-g -O3  $CCOPT"

 elif test "X$psblas_cv_fc" == X"xlf" ; then
   # XL compiler : consider using -qarch=auto
     CCOPT="-O3 -qarch=auto $CCOPT"
 elif test "X$psblas_cv_fc" == X"ifc" ; then
   # other compilers ..
     CCOPT="-O3 $CCOPT"
 elif test "X$psblas_cv_fc" == X"pg" ; then
   # other compilers ..
     CCOPT="-fast $CCOPT"
  # NOTE : PG & Sun use -fast instead -O3
 elif test "X$psblas_cv_fc" == X"sun" ; then
   # other compilers ..
     CCOPT="-fast $CCOPT"
 elif test "X$psblas_cv_fc" == X"cray" ; then
     CCOPT="-O3 $CCOPT"
     MPICC="cc"
 elif test "X$psblas_cv_fc" == X"nag" ; then
   # using GCC in conjunction with NAG.
     CCOPT="-O2"
 elif test "X$psblas_cv_fc" == X"nvidia" ; then
   # using GCC in conjunction with NVIDIA
     CCOPT="-O2"
 else 
     CCOPT="-g -O2 $CCOPT"
 fi
fi
#CFLAGS="${CCOPT}"
if test "X$CXXOPT" == "X" ; then
  CXXOPT="$CXXFLAGS";
fi	
if test "X$CXXOPT" == "X" ; then
 if test "X$psblas_cv_fc" == "Xgcc" ; then
 # note that no space should be placed around the equality symbol in assignements
 # Note : 'native' is valid _only_ on GCC/x86  (32/64 bits)
   CXXOPT="-g -O3  $CXXOPT"

 elif test "X$psblas_cv_fc" == X"xlf" ; then
   # XL compiler : consider using -qarch=auto
     CXXOPT="-O3 -qarch=auto $CXXOPT"
 elif test "X$psblas_cv_fc" == X"ifc" ; then
   # other compilers ..
     CXXOPT="-O3 $CXXOPT"
 elif test "X$psblas_cv_fc" == X"pg" ; then
   # other compilers ..
     CXXCOPT="-fast $CXXOPT"
  # NOTE : PG & Sun use -fast instead -O3
 elif test "X$psblas_cv_fc" == X"sun" ; then
   # other compilers ..
     CXXOPT="-fast $CXXOPT"
 elif test "X$psblas_cv_fc" == X"cray" ; then
     CXXOPT="-O3 $CXXOPT"
     MPICXX="CC"
 else 
     CXXOPT="-g -O3 $CXXOPT"
 fi
fi

# Honor FCFLAGS if they were specified explicitly, but --with-fcopt take precedence
if test "X$FCOPT" == "X" ; then
  FCOPT="$FCFLAGS";
fi
   

if test "X$FCOPT" == "X" ; then
 if test "X$psblas_cv_fc" == "Xgcc" ; then
 # note that no space should be placed around the equality symbol in assignations
 # Note : 'native' is valid _only_ on GCC/x86  (32/64 bits)
   FCOPT="-g -O3 $FCOPT"  
 elif test "X$psblas_cv_fc" == X"xlf" ; then
   # XL compiler : consider using -qarch=auto
     FCOPT="-O3 -qarch=auto  -qlanglvl=extended -qxlf2003=polymorphic:autorealloc $FCOPT"
     FCFLAGS="-qhalt=e -qlanglvl=extended -qxlf2003=polymorphic:autorealloc $FCFLAGS"
 elif test "X$psblas_cv_fc" == X"ifc" ; then
   # other compilers ..
     FCOPT="-O3 -recursive $FCOPT"
 elif test "X$psblas_cv_fc" == X"pg" ; then
   # other compilers ..
     FCOPT="-fast $FCOPT"
 elif test "X$psblas_cv_fc" == X"flang" ; then
   # other compilers ..
     FCOPT="-O3"
  # NOTE : PG & Sun use -fast instead -O3
 elif test "X$psblas_cv_fc" == X"sun" ; then
   # other compilers ..
     FCOPT="-fast $FCOPT"
 elif test "X$psblas_cv_fc" == X"cray" ; then
     FCOPT="-O3 -em -J. $FCOPT"
 elif test "X$psblas_cv_fc" == X"nag" ; then
   # NAG  compiler ..
     FCOPT="-O2 "
  # NOTE : PG & Sun use -fast instead -O3
 elif test "X$psblas_cv_fc" == X"nvidia" ; then
   # other compilers ..
     FCOPT="-O3 -fPIC"
 else 
     FCOPT="-g -O2 $FCOPT"
 fi
fi
if test "X$psblas_cv_fc" == X"nag" ; then
   # Add needed options 
     FCOPT="$FCOPT -dcfuns -f2003 -wmismatch=mpi_scatterv,mpi_alltoallv,mpi_gatherv,mpi_allgatherv"
     EXTRA_OPT="$EXTRA_OPT -mismatch_all"
fi
if test "X$psblas_cv_fc" == "Xgcc" ; then
  FCOPT="-frecursive $FCOPT"  
dnl   PAC_HAVE_GFORTRAN_10(
dnl	[FCOPT="-fallow-argument-mismatch $FCOPT"],
dnl        [])  
fi
if test "X$psblas_cv_fc" == X"nvidia" ; then
     EXTRA_NVCC="$EXTRA_NVCC -Xcompiler=-fPIC"
fi

# COPT,FCOPT are aliases for CFLAGS,FCFLAGS .
##############################################################################
# Compilers variables selection 
##############################################################################
FC=${FC}
CC=${CC}
CXX=${CXX}
CCOPT="$CCOPT $C99OPT"


##############################################################################
# Choice of our compilers, needed by Make.inc
##############################################################################
if test "X$FLINK" == "X" ; then
   FLINK=${MPF90}
fi

##############################################################################
#
#      Include flags and Module file names for dependencies.
#
##############################################################################
BASEMODNAME=psb_base_mod
PRECMODNAME=psb_prec_mod
METHDMODNAME=psb_linsolve_mod
UTILMODNAME=psb_util_mod

if test "X$psblas_cv_fc" == X"cray" 
then
   MODEXT=".mod"
   FMFLAG="-I"
   FIFLAG="-I"
   BASEMODNAME=PSB_BASE_MOD
   PRECMODNAME=PSB_PREC_MOD
   METHDMODNAME=PSB_LINSOLVE_MOD
   UTILMODNAME=PSB_UTIL_MOD

else 
   AX_F90_MODULE_EXTENSION
   AX_F90_MODULE_FLAG
   MODEXT=".$ax_cv_f90_modext"
   FMFLAG="${ax_cv_f90_modflag%%[ ]*}"
   FIFLAG=-I
fi
###############################################################################

###############################################################################
# NOTE :
# Missing stuff : 
# 		In the case the detected fortran compiler is ifort, icc or gcc
#		should be valid options.
#		The same for pg (Portland Group compilers).
###############################################################################


###############################################################################
# Custom test : do we have a module or include for MPI Fortran interface?
if test x"$pac_cv_serial_mpi" == x"yes" ; then
   FDEFINES="$psblas_cv_define_prepend-DPSB_SERIAL_MPI $psblas_cv_define_prepend-DPSB_MPI_MOD $FDEFINES";
  dnl CDEFINES="-DPSB_SERIAL_MPI $CDEFINES"
else 
 PAC_FORTRAN_CHECK_HAVE_MPI_MOD_F08()
 if test x"$pac_cv_mpi_f08" == x"yes" ; then
dnl    FDEFINES="$psblas_cv_define_prepend-DPSB_MPI_MOD_F08 $FDEFINES";
    FDEFINES="$psblas_cv_define_prepend-DPSB_MPI_MOD $FDEFINES";
  else					     	     
    PAC_FORTRAN_CHECK_HAVE_MPI_MOD(
 	  [FDEFINES="$psblas_cv_define_prepend-DPSB_MPI_MOD $FDEFINES"],
	  [FDEFINES="$psblas_cv_define_prepend-DPSB_MPI_H $FDEFINES"])	  
 fi
fi

PAC_ARG_WITH_IPK
PAC_ARG_WITH_LPK
# Defaults for PSB_IPK/PSB_LPK
if test x"$pac_cv_ipk_size" == x"" ; then
  pac_cv_ipk_size=4
fi
if test x"$pac_cv_lpk_size" == x"" ; then
  pac_cv_lpk_size=8
fi
# Enforce sensible combination
if (( $pac_cv_lpk_size < $pac_cv_ipk_size )); then
   AC_MSG_NOTICE([[Invalid combination of size specs PSB_IPK ${pac_cv_ipk_size} PSB_LPK ${pac_cv_lpk_size}. ]]);
   AC_MSG_NOTICE([[Forcing equal values]])	
   pac_cv_lpk_size=$pac_cv_ipk_size;	
fi				
PSB_IPKDEF="#define PSB_IPK$pac_cv_ipk_size"
PSB_LPKDEF="#define PSB_LPK$pac_cv_lpk_size"
FDEFINES="$psblas_cv_define_prepend-DPSB_IPK${pac_cv_ipk_size} $FDEFINES";
FDEFINES="$psblas_cv_define_prepend-DPSB_LPK${pac_cv_lpk_size} $FDEFINES";	
dnl CDEFINES="-DPSB_IPK${pac_cv_ipk_size} -DPSB_LPK${pac_cv_lpk_size} $CDEFINES"

FLINK="$MPIFC"
CLINK="$MPICC"	
PAC_ARG_OPENMP()
if test x"$pac_cv_openmp" == x"yes" ; then
   FDEFINES="$psblas_cv_define_prepend-DPSB_OPENMP $FDEFINES";
   CDEFINES="$CDEFINES";
   CHAVE_OPENMP="#define PSB_OPENMP"
   FCOPT="$FCOPT $pac_cv_openmp_fcopt";
   CCOPT="$CCOPT $pac_cv_openmp_ccopt";
   CXXOPT="$CXXOPT $pac_cv_openmp_cxxopt";	
   FLINK="$FLINK $pac_cv_openmp_fcopt";
   CLINK="$CLINK $pac_cv_openmp_fcopt";	
fi
#
# Tests for support of various Fortran features; some of them are critical,
# some optional
#

#
# Critical features
#
PAC_FORTRAN_TEST_TR15581( 
	[],
        [AC_MSG_ERROR([Sorry, cannot build PSBLAS without support for TR15581. 
 Please get a Fortran compiler that supports it, e.g. GNU Fortran 6.0.])]
)

PAC_FORTRAN_TEST_EXTENDS( 
	[],
        [AC_MSG_ERROR([Sorry, cannot build PSBLAS without support for EXTENDS. 
 Please get a Fortran compiler that supports it, e.g. GNU Fortran 6.0.])]
)

PAC_FORTRAN_TEST_CLASS_TBP( 
	[],
        [AC_MSG_ERROR([Sorry, cannot build PSBLAS without support for CLASS and type bound procedures. 
 Please get a Fortran compiler that supports them, e.g. GNU Fortran 6.0.])]
)

PAC_FORTRAN_TEST_SOURCE( 
	[],
        [AC_MSG_ERROR([Sorry, cannot build PSBLAS without support for SOURCE= allocation. 
 Please get a Fortran compiler that supports it, e.g. GNU Fortran 6.0.])]
)

PAC_FORTRAN_HAVE_MOVE_ALLOC(
	[],
        [AC_MSG_ERROR([Sorry, cannot build PSBLAS without support for MOVE_ALLOC. 
 Please get a Fortran compiler that supports it, e.g. GNU Fortran 6.0.])]
)

PAC_FORTRAN_TEST_ISO_C_BIND( 
	[],
        [AC_MSG_ERROR([Sorry, cannot build PSBLAS without support for ISO_C_BINDING. 
 Please get a Fortran compiler that supports it, e.g. GNU Fortran 6.0.])]
)

PAC_FORTRAN_TEST_SAME_TYPE( 
	[],
        [AC_MSG_ERROR([Sorry, cannot build PSBLAS without support for SAME_TYPE_AS. 
 Please get a Fortran compiler that supports it, e.g. GNU Fortran 6.0.])]
)

PAC_FORTRAN_TEST_EXTENDS_TYPE( 
	[],
        [AC_MSG_ERROR([Sorry, cannot build PSBLAS without support for EXTENDS_TYPE_OF. 
 Please get a Fortran compiler that supports it, e.g. GNU Fortran 6.0.])]
)

PAC_FORTRAN_TEST_MOLD( 
	[],
        [AC_MSG_ERROR([Sorry, cannot build PSBLAS without support for MOLD= allocation. 
 Please get a Fortran compiler that supports it, e.g. GNU Fortran 6.0.])]
)

PAC_FORTRAN_TEST_SUBMODULES(
	[],
	[AC_MSG_ERROR([Sorry, cannot build without support for SUBMODULES.
	Please get a Fortran compiler that supports it, e.g. GNU Fortran 6.0.])],
)

PAC_FORTRAN_TEST_VOLATILE(
	[],
        [AC_MSG_ERROR([Sorry, cannot build PSBLAS without support for	VOLATILE])]	
)

PAC_FORTRAN_TEST_ISO_FORTRAN_ENV(
	[],
        [AC_MSG_ERROR([Sorry, cannot build PSBLAS without support for	ISO_FORTRAN_ENV])]	
)

PAC_FORTRAN_TEST_FINAL( 
	[],
        [AC_MSG_ERROR([Sorry, cannot build PSBLAS without support for FINAL])]	
)


#
# Optional features
#


PAC_FORTRAN_TEST_GENERICS( 
	[],
	[FDEFINES="$psblas_cv_define_prepend-DPSB_HAVE_BUGGY_GENERICS $FDEFINES"]
)

PAC_FORTRAN_TEST_FLUSH( 
	[FDEFINES="$psblas_cv_define_prepend-DPSB_HAVE_FLUSH_STMT $FDEFINES"],
)

######################
# Extract version data
######################
#PAC_EXTRACT_PSBLAS_VERSION
CFILE="base/modules/psb_const_mod.F90";
PSBLASMAJOR=`cat $CFILE| grep version_major | $AWK '{print $6;}'`;
PSBLASMINOR=`cat $CFILE| grep version_minor| $AWK '{print $6;}'`;
PSBLASPATCH=`cat $CFILE| grep patchlevel| $AWK '{print $6;}'`;
PSBLASSTRING=`cat $CFILE | grep version_string | $AWK '{print $6;}'`;
PSBLASDUPNUL=`cat $CFILE| grep dupl_null | $AWK '{print $6;}'`;
PSBLASDUPADD=`cat $CFILE| grep "psb_dupl_add_   =" | $AWK '{print $6;}'`;
PSBLASDUPOVW=`cat $CFILE| grep dupl_ovwrt| $AWK '{print $6;}'`;
PSBLASDUPERR=`cat $CFILE| grep dupl_err| $AWK '{print $6;}'`;
PSBLASDUPDEF=`cat $CFILE| grep dupl_def| $AWK '{print $6;}' | tr a-z A-Z | sed s/\_$// `;
PSBLASUPDSRC=`cat $CFILE| grep "psb_upd_srch_   ="| $AWK '{print $6;}' `;
PSBLASUPDPRM=`cat $CFILE| grep "psb_upd_perm_   ="| $AWK '{print $6;}' `;
PSBLASUPDDEF=`cat $CFILE| grep "psb_upd_dflt_   ="| $AWK '{print $6;}' | tr a-z A-Z | sed s/\_$//`;
PSBLASBLDNOR=`cat $CFILE| grep matbld_noremote| $AWK '{print $6;}'`;
PSBLASBLDRMT=`cat $CFILE| grep matbld_remote| $AWK '{print $6;}'`;	

CFILE="base/modules/desc/psb_desc_const_mod.f90";
PSBSWPSND=`cat $CFILE| grep swap_send| $AWK '{print $6;}'`;
PSBSWPRCV=`cat $CFILE| grep swap_recv| $AWK '{print $6;}'`;
PSBSWPSYN=`cat $CFILE| grep swap_sync| $AWK '{print $6;}'`;
PSBSWPMPI=`cat $CFILE| grep swap_mpi| $AWK '{print $6;}'`;	
PSBNONE=`cat $CFILE| grep psb_none| $AWK '{print $6;}'`;
PSBSUM=`cat $CFILE| grep psb_sum| $AWK '{print $6;}'`;
PSBAVG=`cat $CFILE| grep psb_avg| $AWK '{print $6;}'`;
PSBSQRT=`cat $CFILE| grep square_root| $AWK '{print $6;}'`;
PSBSETZ=`cat $CFILE| grep psb_setzero| $AWK '{print $6;}'`;
PSBCLCSTR=`cat $CFILE| grep collective_start| $AWK '{print $6;}'`;
PSBCLCEND=`cat $CFILE| grep collective_end| $AWK '{print $6;}'`;
PSBCLCSYN=`cat $CFILE| grep collective_sync| $AWK '{print $6;}'`;

AC_MSG_RESULT([ version  $PSBLASSTRING])

###############################################################################
#	Additional pathname stuff (yes, it is redundant and confusing...)
###############################################################################

# -I
if test x"$INCLUDEPATH" != "x" ; then
	FINCLUDES="$FINCLUDES $INCLUDEPATH"
	CINCLUDES="$CINCLUDES $INCLUDEPATH"
fi

# -L
if test x"$LIBRARYPATH" != "x" ; then
	FINCLUDES="$FINCLUDES $LIBRARYPATH"
fi

# -I
if test x"$MODULE_PATH" != "x" ; then
	FINCLUDES="$FINCLUDES $MODULE_PATH"
fi

###############################################################################
#	Parachute rules for ar and ranlib ... (could cause problems)
###############################################################################
AC_PROG_AR
AR="${AR} -cr"
AC_PROG_RANLIB

###############################################################################
#		BLAS  library presence checks
###############################################################################

# Note : The libmkl.a (Intel Math Kernel Library) library could be used, too.
# It is sufficient to specify it as -lmkl in the CLIBS or FLIBS or LIBS 
# and specify its path adjusting -L/path in CFLAGS.

# Right now it is a matter of user's taste when linking custom applications.
# But PSBLAS examples could take advantage of these libraries, too.

PAC_BLAS([], [AC_MSG_ERROR([[Cannot find BLAS library, specify a path using --with-blas=DIR/LIB (for example --with-blas=/usr/path/lib/libcxml.a)]])])
PAC_LAPACK(
[FDEFINES="$psblas_cv_define_prepend-DPSB_HAVE_LAPACK $FDEFINES"],
)
AC_LANG([C])


###############################################################################
#		BLACS library presence checks
###############################################################################
#AC_LANG([C])
#if test x"$pac_cv_serial_mpi" == x"no" ; then
#save_FC="$FC";
#save_CC="$CC";
#FC="$MPIFC";
#CC="$MPICC";
#PAC_CHECK_BLACS
#FC="$save_FC";
#CC="$save_CC";
#fi

PAC_MAKE_IS_GNUMAKE

###############################################################################
#		METIS, SuperLU, SuperLU_Dist UMFPack libraries presence checks
###############################################################################

# Note : also SuperLUStat,superlu_gridexit,.. 
# Note : SuperLU_Dist produces superlu.a by default..
# Note : THESE WERE NOT TESTED
#AC_CHECK_LIB(superlu,[superlu_malloc_dist],psblas_cv_have_superludist=yes,psblas_cv_have_superludist=no)
#AC_CHECK_LIB(superlu,[superlu_malloc],psblas_cv_have_superlu=yes,psblas_cv_have_superlu=no)
# Note : also umfdi_local_search, ...
#AC_CHECK_LIB(umf,umfpack_di_solve,psblas_cv_have_umfpack=yes,psblas_cv_have_umfpack=no,[amd])

dnl AC_ARG_WITH(rsb, AS_HELP_STRING([--with-rsb], [Specify Recursive Sparse BLAS library linkage info (that is, the output of librsb-config  --static --ldflags, or a directory where the usual bin/include/lib subdirs with a regular RSB installation resides, or nothing to make the configure script invoke librsb-config)]), [if test x"$withval" = xno; then
dnl want_rsb_libs= ; else if test x"$withval" = xyes ; then want_rsb_libs=yes ; else want_rsb_libs="$withval" ; fi ; fi], [want_rsb_libs=""])
dnl if test x"$want_rsb_libs" != x ; then
dnl 	if test x"$want_rsb_libs" = xyes ; then
dnl 		want_rsb_libs="`librsb-config --static --ldflags`"
dnl 	else
dnl 		if test -d "$want_rsb_libs" ; then
dnl 			want_rsb_libs="`$want_rsb_libs/bin/librsb-config --static --ldflags`"
dnl 		else
dnl 			true;
dnl 			# we assume want_rsb_libs are linkage parameters
dnl 		fi
dnl 	fi
dnl 	FDEFINES="$FDEFINES $psblas_cv_define_prepend-DPSB_HAVE_LIBRSB"
dnl fi
dnl RSB_LIBS="$want_rsb_libs"
dnl LIBS="$RSB_LIBS ${LIBS}"
dnl AC_CHECK_HEADERS([rsb.h], [ LIBS="${LIBS} $want_rsb_libs"], [])

PAC_CHECK_METIS

AC_MSG_CHECKING([Compatibility between metis and PSB_LPK])
if  test  "x$pac_cv_lpk_size" == "x4" ; then
  if test  "x$pac_cv_metis_idx" == "x64" ; then
  dnl mismatch between metis size and PSBLAS PSB_LPK
       psblas_cv_have_metis="no";
 dnl 
   fi
 fi			   
 if test "x$pac_cv_lpk_size" == "x8" ; then
   if test "x$pac_cv_metis_idx" == "x32" ; then 
   dnl mismatch between metis size and PSBLAS PSB_LPK
      psblas_cv_have_metis="no";
   fi
 fi			   
AC_MSG_RESULT([$psblas_cv_have_metis])

if test "x$pac_cv_metis_idx" == "xunknown" ; then
  dnl mismatch between metis size and PSBLAS PSB_LPK
     AC_MSG_NOTICE([Unknown  METIS bitsize.])	
     $psblas_cv_have_metis = "no";
fi		   
if test "x$pac_cv_metis_real" == "xunknown" ; then
  dnl mismatch between metis size and PSBLAS PSB_LPK
     AC_MSG_NOTICE([Unknown  METIS REAL bitsize.])	
     $psblas_cv_have_metis = "no";
fi		   
if test "x$psblas_cv_have_metis" == "xyes" ; then 
   FDEFINES="$psblas_cv_define_prepend-DPSB_HAVE_METIS $psblas_cv_define_prepend-DPSB_METIS_$pac_cv_metis_idx $psblas_cv_define_prepend-DPSB_METIS_REAL_$pac_cv_metis_real $FDEFINES"
   CDEFINES="$psblas_cv_metis_includes $CDEFINES"
   METISINCFILE=$psblas_cv_metisincfile
   CHAVEMETIS="#define PSB_HAVE_METIS"
   CINTMETIS="#define PSB_METIS_$pac_cv_metis_idx"
   CREALMETIS="#define PSB_METIS_REAL_$pac_cv_metis_real"	
fi

PAC_CHECK_AMD
if test "x$psblas_cv_have_amd" == "xyes" ; then 
   FDEFINES="$psblas_cv_define_prepend-DPSB_HAVE_AMD $FDEFINES"
   CDEFINES="$psblas_cv_amd_includes $CDEFINES"
   CHAVEAMD="#define PSB_HAVE_AMD"
fi


PAC_ARG_CUDA()
PAC_ARG_CUDA_AWARE_MPI()
if test "x$pac_cv_cuda" == "xyes"; then
if test "x$pac_cv_ipk_size" != "x4"; then
  AC_MSG_NOTICE([For CUDA I need psb_ipk_ to be 4 bytes but it is $pac_cv_ipk_size,  disabling CUDA/SPGPU])
  pac_cv_cuda="no";
  PSB_HAVE_CUDA="no";
  CUDA_CC="";	
  CUDAD="";
  CUDALD="";
  CUDEFINES="";
  CUDA_DEFINES="";
  CUDA_INCLUDES="";
  CUDA_LIBS="";
  FCUDEFINES="";
  CCUDEFINES="";
  CXXCUDEFINES="";
else

     PAC_CHECK_CUDA()
	   
     if test "x$pac_cv_have_cuda" == "xyes"; then
   
      PAC_CHECK_CUDA_VERSION()
      dnl PAC_CHECK_SPGPU()
      PSB_CUDA_VERSION="$pac_cv_cuda_version";
      if (( ${PSB_CUDA_VERSION} > 15010 )); then
         AC_MSG_NOTICE([Unsupported CUDA version ${PSB_CUDA_VERSION} disabling CUDA])
         pac_cv_cuda="no";
         PSB_HAVE_CUDA="no";
         CUDA_CC="";	
         CUDAD="";
         CUDALD="";
         CUDEFINES="";
         CUDA_DEFINES="";
         CUDA_INCLUDES="";
         CUDA_LIBS="";
         FCUDEFINES="";
         CCUDEFINES="";
         CXXCUDEFINES="";
      else
         AC_MSG_NOTICE([CUDA version ${PSB_CUDA_VERSION}])
         PSB_HAVE_CUDA="yes";
         PSB_CUDA_SHORT_VERSION=$(expr $pac_cv_cuda_version / 1000);
         CUDA_DEFINES="-DPSB_HAVE_CUDA -DPSB_CUDA_SHORT_VERSION=${PSB_CUDA_SHORT_VERSION} -DPSB_CUDA_VERSION=${PSB_CUDA_VERSION}";
         CHAVECUDA="#define PSB_HAVE_CUDA"
         CSHORTVCUDA="#define PSB_CUDA_SHORT_VERSION ${PSB_CUDA_SHORT_VERSION}"
         CVERSIONCUDA="#define PSB_CUDA_VERSION ${PSB_CUDA_VERSION}"
         if test "x$pac_cv_cuda_aware_mpi" == "xforce"; then
            CCUDAAWAREMPI="#define PSB_CUDA_AWARE_MPI_FORCE"
         elif test "x$pac_cv_cuda_aware_mpi" == "xno"; then
            CCUDAAWAREMPI="#define PSB_CUDA_AWARE_MPI_NO"
         fi
	 dnl    SPGPU_LIBS="-lspgpu";	
         CUDAD=cudad;
         CUDAMODS=cudamods;
         CUDALD=cudald;
         LPSB_CUDA="-lpsb_cuda -lpsb_ext";	
         EXTRALDLIBS="-lstdc++";
         AC_MSG_NOTICE([At this point GPUTARGET is $CUDAD $CUDALD])
   
         PAC_ARG_WITH_CUDACC()
         if test "x$pac_cv_cudacc" == "x"; then
            pac_cv_cudacc="75,80,86";
            CUDA_CC="$pac_cv_cudacc";
         fi
         if (( $pac_cv_cuda_version >= 11070  ))
         then 
           CUDEFINES="--dopt=on";
         fi	
         for cc in `echo $pac_cv_cudacc|sed 's/,/ /gi'`
         do
           CUDEFINES="$CUDEFINES -gencode arch=compute_$cc,code=sm_$cc";
         done
         if test "x$pac_cv_cuda_version" != "xunknown"; then
         dnl      CUDEFINES="$CUDEFINES ${CUDA_DEFINES}"
	 FCUDEFINES=" ${CUDA_DEFINES}"
	 dnl         CCUDEFINES=" ${CUDA_DEFINES}"
          dnl CXXCUDEFINES=" ${CUDA_DEFINES}"	
        fi
     fi
  fi
fi
fi

PAC_ARG_OPENACC()
dnl AC_ARG_ENABLE([openacc],
dnl    [AS_HELP_STRING([--disable-openacc], [do not use Openacc])])
if test x"$pac_cv_openacc" == x"yes" ; then
   PAC_ARG_WITH_FLAGS(extraopenacc,EXTRAOPENACC)
   dnl if test false; then
   AX_C_OPENACC()
   CCOPENACC="$ax_cv_prog_c_openacc";
   AX_CXX_OPENACC()
   CXXOPENACC="$ax_cv_prog_cxx_openacc";
   AX_FC_OPENACC()
   FCOPENACC="$ax_cv_prog_fc_openacc";
    dnl AX_OPENACC()
    dnl 
    dnl CXXOPENACC="$ax_cv_prog_cxx_openacc";	
    dnl FCOPENACC="$ax_cv_prog_fc_openacc";   
   dnl else   
dnl   AC_MSG_NOTICE([OpenACC 1 flags CC $CCOPENACC CXX $CXXOPENACC FC $FCOPENACC])   
   PAC_ARG_WITH_FLAGS(ccopenacc,CCOPENACC)	
   PAC_ARG_WITH_FLAGS(cxxopenacc,CXXOPENACC)
   PAC_ARG_WITH_FLAGS(fcopenacc,FCOPENACC)
dnl   AC_MSG_NOTICE([OpenACC 2 flags CC $CCOPENACC CXX $CXXOPENACC FC $FCOPENACC])	
dnl   CCOPENACC="$ax_cv_prog_c_openacc";
dnl   CXXOPENACC="$ax_cv_prog_cxx_openacc";	
dnl   FCOPENACC="$ax_cv_prog_fc_openacc";   
dnl   fi
   CCOPENACC="$CCOPENACC   $EXTRAOPENACC";
   CXXOPENACC="$CXXOPENACC   $EXTRAOPENACC";
   FCOPENACC="$FCOPENACC   $EXTRAOPENACC";
dnl   AC_MSG_NOTICE([OpenACC 3 flags CC $CCOPENACC CXX $CXXOPENACC FC $FCOPENACC])	   
   OACCD=oaccd;
   OACCMODS=oaccmods;
   OACCLD=oaccld;
   LPSB_OACC="-lpsb_openacc -lpsb_ext";	
   FOACCDEFINES=" -DPSB_HAVE_OPENACC"
   
   #FCOPT="$FCOPT    $FCOPENACC";
   #CCOPT="$CCOPT    $CCOPENACC"	
   #CXXOPT="$CXXOPT  $CXXOPENACC"		
   #FLINK="$FLINK $FCOPENACC";
fi

###############################################################################
dnl PAC_ARG_WITH_LIBRSB()
LIBRSB_DIR="$pac_cv_librsb_dir";
AC_MSG_CHECKING([for LIBRSB install dir])
case $LIBRSB_DIR in 
     /*) ;; 
     *) dnl AC_MSG_ERROR([The LIBRSB installation dir must be an absolute pathname
 dnl specified with --with-librsb=/path/to/librsb])
esac
dnl if test ! -d "$LIBRSB_DIR" ; then 
dnl    AC_MSG_ERROR([Could not find LIBRSB build dir $LIBRSB_DIR!])	
dnl fi
pac_cv_status_file="$LIBRSB_DIR/librsb.a"
if test ! -f "$pac_cv_status_file" ; then 
  AC_MSG_RESULT([no])
  #AC_MSG_ERROR([Could not find an installation  in $LIBRSB_DIR.])
else
  AC_MSG_RESULT([$LIBRSB_DIR])
  RSBTARGETLIB=rsbd;
  RSBTARGETOBJ=rsbobj;
  CHAVELIBRSB="#define PSB_HAVE_LIBRSB"
fi





###############################################################################
#		Library target directory and archive files.
###############################################################################

LIBDIR=lib
BASELIBNAME=libpsb_base.a
PRECLIBNAME=libpsb_prec.a
METHDLIBNAME=libpsb_linsolve.a
UTILLIBNAME=libpsb_util.a

###############################################################################
# Variable substitutions : the Make.inc.in will have these @VARIABLES@
# substituted.

AC_SUBST(FDEFINES)
AC_SUBST(CDEFINES)
AC_SUBST(BASEMODNAME)
AC_SUBST(PRECMODNAME)
AC_SUBST(METHDMODNAME)
AC_SUBST(UTILMODNAME)
AC_SUBST(BASELIBNAME)
AC_SUBST(MPIFC)
AC_SUBST(MPICC)
AC_SUBST(FCOPT)
AC_SUBST(CCOPT)
AC_SUBST(CXXOPT)
AC_SUBST(EXTRA_OPT)
AC_SUBST(EXTRA_NVCC)
AC_SUBST(FAKEMPI)
AC_SUBST(FIFLAG)
AC_SUBST(FMFLAG)
AC_SUBST(MODEXT)
AC_SUBST(FLINK)
AC_SUBST(CLINK)
AC_SUBST(LIBS)
AC_SUBST(FLIBS)
AC_SUBST(AR)
AC_SUBST(RANLIB)
AC_SUBST(MPIFC)
AC_SUBST(MPIFCC)

AC_SUBST(INSTALL)
AC_SUBST(INSTALL_DATA)
AC_SUBST(INSTALL_DIR)
AC_SUBST(INSTALL_LIBDIR)
AC_SUBST(INSTALL_INCLUDEDIR)
AC_SUBST(INSTALL_DOCSDIR)
AC_SUBST(INSTALL_SAMPLESDIR)
AC_SUBST(INSTALL_MODULESDIR)

AC_SUBST(BLAS_LIBS)
AC_SUBST(AMD_LIBS)
AC_SUBST(METIS_LIBS)
AC_SUBST(LAPACK_LIBS)

AC_SUBST(CINCLUDES)
AC_SUBST(FINCLUDES)

PSBLASRULES='
PSBLDLIBS=$(LAPACK) $(BLAS) $(METIS_LIB) $(AMD_LIB) $(FLIBS) $(LIBS)
CXXDEFINES=$(PSBCXXDEFINES) 
CDEFINES=$(PSBCDEFINES) 
FDEFINES=$(PSBFDEFINES) 
CCFLAGS=$(CCOPT)
FCFLAGS=$(FCOPT)
CXXFLAGS=$(CXXOPT)

	

# These should be portable rules, arent they?
.c.o:
	$(CC) $(CCFLAGS)   $(CINCLUDES) $(CDEFINES) -c $< -o $@
.f90.o:
	$(FC) $(FCFLAGS)   $(FINCLUDES) -c $< -o $@
.F90.o:
	$(FC) $(FCFLAGS)   $(FINCLUDES) $(FDEFINES) -c $< -o $@
.cpp.o:
	$(CXX) $(CXXFLAGS) $(CXXINCLUDES) $(CXXDEFINES) -c $< -o $@'


AC_SUBST(PSB_IPKDEF)
AC_SUBST(PSB_LPKDEF)
AC_SUBST(PSBLASMAJOR)
AC_SUBST(PSBLASMINOR)
AC_SUBST(PSBLASPATCH)
AC_SUBST(PSBLASSTRING)
AC_SUBST(PSBLASDUPNUL)
AC_SUBST(PSBLASDUPADD)
AC_SUBST(PSBLASDUPOVW)
AC_SUBST(PSBLASDUPERR)
AC_SUBST(PSBLASDUPDEF)
AC_SUBST(PSBLASDUPDEF)
AC_SUBST(PSBLASUPDSRC)
AC_SUBST(PSBLASUPDPRM)
AC_SUBST(PSBLASUPDDEF)
AC_SUBST(PSBLASBLDNOR)
AC_SUBST(PSBLASBLDRMT)

AC_SUBST(PSBSWPSND)
AC_SUBST(PSBSWPRCV)
AC_SUBST(PSBSWPSYN)
AC_SUBST(PSBSWPMPI)
AC_SUBST(PSBNONE)
AC_SUBST(PSBSUM)
AC_SUBST(PSBAVG)
AC_SUBST(PSBSQRT)
AC_SUBST(PSBSETZ)
AC_SUBST(PSBCLCSTR)
AC_SUBST(PSBCLCEND)
AC_SUBST(PSBCLCSYN)


AC_SUBST(CSERIALMPI)
AC_SUBST(CHAVE_OPENMP)
AC_SUBST(CHAVEMETIS)
AC_SUBST(CINTMETIS)
AC_SUBST(CREALMETIS)
AC_SUBST(CHAVEAMD)
AC_SUBST(CHAVECUDA)
AC_SUBST(CSHORTVCUDA)
AC_SUBST(CVERSIONCUDA)
AC_SUBST(CCUDAAWAREMPI)
AC_SUBST(PSBLASRULES)
AC_SUBST(LIBDIR)
AC_SUBST(RSB_LIBS)
AC_SUBST(CHAVELIBRSB)
AC_SUBST(BASELIBNAME)
AC_SUBST(PRECLIBNAME)
AC_SUBST(METHDLIBNAME)
AC_SUBST(UTILLIBNAME)
AC_SUBST(METISINCFILE)
AC_SUBST(OACCD)
AC_SUBST(OACCMODS)
AC_SUBST(OACCLD)
AC_SUBST(FCOPENACC)
AC_SUBST(CCOPENACC)
AC_SUBST(CXXOPENACC)
AC_SUBST(LPSB_OACC)
AC_SUBST(FOACCDEFINES)

AC_SUBST(SPGPU_FLAGS)
dnl AC_SUBST(SPGPU_DIR)
dnl AC_SUBST(SPGPU_INCLUDES)
dnl AC_SUBST(SPGPU_INCDIR)
AC_SUBST(EXTRALDLIBS)
AC_SUBST(CUDA_DIR)
AC_SUBST(CUDA_DEFINES)
AC_SUBST(FCUDEFINES)
AC_SUBST(CCUDEFINES)
AC_SUBST(CXXCUDEFINES)	
AC_SUBST(CUDA_INCLUDES)
AC_SUBST(CUDA_LIBS)
AC_SUBST(PSB_CUDA_VERSION)
AC_SUBST(PSB_CUDA_SHORT_VERSION)
AC_SUBST(CUDA_NVCC)
AC_SUBST(CUDEFINES)
AC_SUBST(CUDAD)
AC_SUBST(CUDAMODS)
AC_SUBST(CUDALD)
AC_SUBST(LPSB_CUDA)
AC_SUBST(LIBRSB_LIBS)
AC_SUBST(LIBRSB_INCLUDES)
AC_SUBST(LIBRSB_INCDIR)
AC_SUBST(LIBRSB_DIR)
AC_SUBST(LIBRSB_DEFINES)
AC_SUBST(LRSB)

###############################################################################
# the following files will be created by Automake

AC_CONFIG_FILES([Make.inc])
AC_CONFIG_FILES([base/modules/psb_config.h])
dnl AC_CONFIG_FILES([base/modules/psb_cxxconfig.h])	
AC_CONFIG_FILES([util/psb_metis_int.h])	
AC_OUTPUT()
#AC_OUTPUT(Make.inc Makefile)
###############################################################################

dnl Please note that brackets around variable identifiers are absolutely needed for compatibility..
AC_MSG_NOTICE([
	${PACKAGE_NAME} ${psblas_cv_version} has been configured as follows:

   	MPIFC		      : ${MPIFC}
	MPICC                 : ${MPICC}
	FLINK                 : ${FLINK}

	FDEFINES              : ${FDEFINES}
	CDEFINES              : ${CDEFINES}
	MODEXT                : ${MODEXT}
	FMFLAG                : ${FMFLAG}
   	FCOPT                 : ${FCOPT}
   	CCOPT                 : ${CCOPT}

        EXTRA_OPT             : ${EXTRA_OPT}

	CUDA 		      : ${pac_cv_cuda}
	CUDA_CC               : ${pac_cv_cudacc}
	CUDA_AWARE_MPI        : ${pac_cv_cuda_aware_mpi}

	OPENACC		      : ${pac_cv_openacc}
        FCOPENACC             : ${FCOPENACC}
	OACCD                 : ${OACCD}
	OACCLD                : ${OACCLD}
	
	BLAS                  : ${BLAS_LIBS}

	METIS usable          : ${psblas_cv_have_metis}
	METIS bitsize         : ${pac_cv_metis_idx}
	METIS realsize        : ${pac_cv_metis_real}
	AMD detected          : ${psblas_cv_have_amd}
        LIBS                  : ${LIBS}
dnl Note : we should use LDLIBS sooner or later!
	LDLIBS                : ${LDLIBS}

	LIBRARYPATH           : ${LIBRARYPATH}
	INCLUDEPATH           : ${INCLUDEPATH}
	MODULE_PATH           : ${MODULE_PATH}

	INSTALL_DIR           : ${INSTALL_DIR}

	If you are satisfied, run 'make' to build ${PACKAGE_NAME} and its documentation; otherwise
	type  ./configure --help=short for a complete list of configure options specific to ${PACKAGE_NAME}.
dnl	To install the program and its documentation, run 'make install' if you are root,
dnl	or run 'su -c "make install"' if you are not root.
])
if test x"${pac_cv_openacc}" == x"yes" ; then
   if test x"${FCOPENACC}" == x ; then
   AC_MSG_NOTICE([
   WARNING: OpenACC enabled, but no choice for FCOPENACC compile flag.
   You may want to rerun configure with --with-fcopenacc= ])
  fi  
fi	

###############################################################################

