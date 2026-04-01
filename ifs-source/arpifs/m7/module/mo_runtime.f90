module mo_runtime 
implicit none 
  
public :: abort 
private    
  interface abort
     module procedure abortMsg
     module procedure abortPlan
  end interface abort

contains
 
subroutine abortMsg(msg)

implicit none
  ! Arguments  
  character(len=*)  , intent(in) :: msg
  ! Body 
  write(*,*) "Abort, Message:"
  write(*,*) trim(msg)
  write(*,*) "Program will stop..."

  stop 1  
end subroutine abortMsg

subroutine abortPlan()

implicit none
  stop 1  
end subroutine abortPlan

end module mo_runtime 
