!   
!   
!                             PSBLAS version 3.9
!    
!    (C) Copyright 2026
!  
!        Salvatore Filippone  
!        Fabio Durastante        
!   
!    Redistribution and use in source and binary forms, with or without
!    modification, are permitted provided that the following conditions
!    are met:
!      1. Redistributions of source code must retain the above copyright
!         notice, this list of conditions and the following disclaimer.
!      2. Redistributions in binary form must reproduce the above copyright
!         notice, this list of conditions, and the following disclaimer in the
!         documentation and/or other materials provided with the distribution.
!      3. The name of the AMG4PSBLAS group or the names of its contributors may
!         not be used to endorse or promote products derived from this
!         software without specific prior written permission.
!   
!    THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
!    ``AS IS'' AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED
!    TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR
!    PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE AMG4PSBLAS GROUP OR ITS CONTRIBUTORS
!    BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
!    CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
!    SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
!    INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
!    CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
!    ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
!    POSSIBILITY OF SUCH DAMAGE.
!   
!  
module psb_data_input_mod
  use psb_base_mod, only : psb_spk_, psb_dpk_, psb_ipk_
  
  interface psb_read_data
    module procedure psb_read_char, psb_read_int, psb_read_int_array,&
         & psb_read_double, psb_read_double_array, &
         & psb_read_single, psb_read_single_array, psb_read_logical,&
         & psb_string_read_char, psb_string_read_int, psb_string_read_int_array,&
         & psb_string_read_double, psb_string_read_double_array,&
         & psb_string_read_single, psb_string_read_single_array, &
         & psb_string_read_logical
  end interface psb_read_data

  character(len=4096), private  :: charbuf
  character, private, parameter :: def_marker="!"
  character, private, parameter :: cmt_marker="%"
  private :: get_buffer
  
contains
  
  subroutine get_buffer(file,buffer)
    integer(psb_ipk_), intent(in)          :: file
    character(len=*), intent(inout)        :: buffer
    integer :: idx
    do 
      read(file,'(a)',end=999) buffer
      buffer = adjustl(buffer)
      idx=index(charbuf,cmt_marker)
      if (idx == 1 ) then
        cycle
      else  
        exit
      end if      
    end do
999 continue
    return
  end subroutine get_buffer
  
  subroutine psb_read_logical(val,file,marker)
    logical, intent(out) :: val
    integer(psb_ipk_), intent(in)          :: file
    character(len=1), optional, intent(in) :: marker

    call get_buffer(file,charbuf)
    call psb_read_data(val,charbuf,marker)

  end subroutine psb_read_logical

  subroutine psb_read_char(val,file,marker)
    character(len=*), intent(out) :: val
    integer(psb_ipk_), intent(in)           :: file
    character(len=1), optional, intent(in) :: marker

    call get_buffer(file,charbuf)
    call psb_read_data(val,charbuf,marker)

  end subroutine psb_read_char

  subroutine psb_read_int(val,file,marker)
    integer(psb_ipk_), intent(out) :: val
    integer(psb_ipk_), intent(in)  :: file
    character(len=1), optional, intent(in) :: marker

    call get_buffer(file,charbuf)
    call psb_read_data(val,charbuf,marker)

  end subroutine psb_read_int

  subroutine psb_read_int_array(val,file,marker)
    integer(psb_ipk_), intent(out) :: val(:)
    integer(psb_ipk_), intent(in)  :: file
    character(len=1), optional, intent(in) :: marker

    call get_buffer(file,charbuf)
    call psb_read_data(val,charbuf,marker)
    
  end subroutine psb_read_int_array

  subroutine psb_read_single(val,file,marker)
    real(psb_spk_), intent(out) :: val
    integer(psb_ipk_), intent(in)         :: file
    character(len=1), optional, intent(in) :: marker

    call get_buffer(file,charbuf)
    call psb_read_data(val,charbuf,marker)

  end subroutine psb_read_single

  subroutine psb_read_single_array(val,file,marker)
    real(psb_spk_), intent(out) :: val(:)
    integer(psb_ipk_), intent(in)         :: file
    character(len=1), optional, intent(in) :: marker

    call get_buffer(file,charbuf)
    call psb_read_data(val,charbuf,marker)

  end subroutine psb_read_single_array

  subroutine psb_read_double(val,file,marker)
    real(psb_dpk_), intent(out) :: val
    integer(psb_ipk_), intent(in)         :: file
    character(len=1), optional, intent(in) :: marker

    call get_buffer(file,charbuf)
    call psb_read_data(val,charbuf,marker)

  end subroutine psb_read_double

  subroutine psb_read_double_array(val,file,marker)
    real(psb_dpk_), intent(out) :: val(:)
    integer(psb_ipk_), intent(in)         :: file
    character(len=1), optional, intent(in) :: marker

    call get_buffer(file,charbuf)
    call psb_read_data(val,charbuf,marker)

  end subroutine psb_read_double_array

  subroutine psb_string_read_char(val,file,marker)
    character(len=*), intent(out) :: val
    character(len=*), intent(in)  :: file
    character(len=1), optional, intent(in) :: marker
    character(len=1)    :: marker_
    character(len=1024) :: charbuf
    integer(psb_ipk_) :: idx
    if (present(marker)) then 
      marker_ = marker
    else
      marker_ = def_marker
    end if
    read(file,'(a)')charbuf
    charbuf = adjustl(charbuf)
    idx=index(charbuf,marker_)
    if (idx == 0) idx = len(charbuf)+1
    read(charbuf(1:idx-1),'(a)') val
  end subroutine psb_string_read_char

  subroutine psb_string_read_int(val,file,marker)
    integer(psb_ipk_), intent(out) :: val
    character(len=*), intent(in)  :: file
    character(len=1), optional, intent(in) :: marker
    character(len=1)    :: marker_
    character(len=1024) :: charbuf
    integer(psb_ipk_) :: idx
    if (present(marker)) then 
      marker_ = marker
    else
      marker_ = def_marker
    end if
    read(file,'(a)')charbuf
    charbuf = adjustl(charbuf)
    idx=index(charbuf,marker_)
    if (idx == 0) idx = len(charbuf)+1
    read(charbuf(1:idx-1),*) val
  end subroutine psb_string_read_int

  subroutine psb_string_read_int_array(val,file,marker)
    integer(psb_ipk_), intent(out) :: val(:)
    character(len=*), intent(in)  :: file
    character(len=1), optional, intent(in) :: marker
    character(len=1)    :: marker_
    character(len=1024) :: charbuf
    integer(psb_ipk_) :: idx
    if (present(marker)) then 
      marker_ = marker
    else
      marker_ = def_marker
    end if
    read(file,'(a)')charbuf
    charbuf = adjustl(charbuf)
    idx=index(charbuf,marker_)
    if (idx == 0) idx = len(charbuf)+1
    read(charbuf(1:idx-1),*) val(:)
  end subroutine psb_string_read_int_array

  subroutine psb_string_read_single(val,file,marker)
    real(psb_spk_), intent(out) :: val
    character(len=*), intent(in)         :: file
    character(len=1), optional, intent(in) :: marker
    character(len=1)    :: marker_
    character(len=1024) :: charbuf
    integer(psb_ipk_) :: idx
    if (present(marker)) then 
      marker_ = marker
    else
      marker_ = def_marker
    end if
    read(file,'(a)')charbuf
    charbuf = adjustl(charbuf)
    idx=index(charbuf,marker_)
    if (idx == 0) idx = len(charbuf)+1
    read(charbuf(1:idx-1),*) val
  end subroutine psb_string_read_single

  subroutine psb_string_read_single_array(val,file,marker)
    real(psb_spk_), intent(out) :: val(:)
    character(len=*), intent(in)         :: file
    character(len=1), optional, intent(in) :: marker
    character(len=1)    :: marker_
    character(len=1024) :: charbuf
    integer(psb_ipk_) :: idx
    if (present(marker)) then 
      marker_ = marker
    else
      marker_ = def_marker
    end if
    read(file,'(a)')charbuf
    charbuf = adjustl(charbuf)
    idx=index(charbuf,marker_)
    if (idx == 0) idx = len(charbuf)+1
    read(charbuf(1:idx-1),*) val(:)
  end subroutine psb_string_read_single_array

  subroutine psb_string_read_double(val,file,marker)
    real(psb_dpk_), intent(out) :: val
    character(len=*), intent(in)         :: file
    character(len=1), optional, intent(in) :: marker
    character(len=1)    :: marker_
    character(len=1024) :: charbuf
    integer(psb_ipk_) :: idx
    if (present(marker)) then 
      marker_ = marker
    else
      marker_ = def_marker
    end if
    read(file,'(a)')charbuf
    charbuf = adjustl(charbuf)
    idx=index(charbuf,marker_)
    if (idx == 0) idx = len(charbuf)+1
    read(charbuf(1:idx-1),*) val
  end subroutine psb_string_read_double

  subroutine psb_string_read_double_array(val,file,marker)
    real(psb_dpk_), intent(out) :: val(:)
    character(len=*), intent(in)         :: file
    character(len=1), optional, intent(in) :: marker
    character(len=1)    :: marker_
    character(len=1024) :: charbuf
    integer(psb_ipk_) :: idx
    if (present(marker)) then 
      marker_ = marker
    else
      marker_ = def_marker
    end if
    read(file,'(a)')charbuf
    charbuf = adjustl(charbuf)
    idx=index(charbuf,marker_)
    if (idx == 0) idx = len(charbuf)+1
    read(charbuf(1:idx-1),*) val(:)
  end subroutine psb_string_read_double_array

  subroutine psb_string_read_logical(val,file,marker)
    logical, intent(out) :: val
    character(len=*), intent(in)         :: file
    character(len=1), optional, intent(in) :: marker
    character(len=1)    :: marker_
    character(len=1024) :: charbuf
    integer(psb_ipk_) :: idx
    if (present(marker)) then 
      marker_ = marker
    else
      marker_ = def_marker
    end if
    read(file,'(a)')charbuf
    charbuf = adjustl(charbuf)
    idx=index(charbuf,marker_)
    if (idx == 0) idx = len(charbuf)+1
    read(charbuf(1:idx-1),*) val
  end subroutine psb_string_read_logical

  function  trim_string(string,marker)
    character(len=*), intent(in) :: string
    character(len=1), optional, intent(in) :: marker
    character(len=len(string))    :: trim_string
    character(len=1)              :: marker_
    integer(psb_ipk_) :: idx
    if (present(marker)) then 
      marker_ = marker
    else
      marker_ = def_marker
    end if
    idx=index(string,marker_)
    trim_string = adjustl(string(idx:))
  end function trim_string

end module psb_data_input_mod

