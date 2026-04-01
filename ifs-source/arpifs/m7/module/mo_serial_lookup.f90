module mo_serial_lookup
    use mo_kind_LT
    use mo_table_lookup
    
    implicit none
    
    public init
    public lookup
    public type_serial_lookup
 

    private
    type type_serial_lookup
        real(kind=rk),    allocatable,dimension(:)   :: lowWghts
        real(kind=rk),    allocatable,dimension(:)   :: interpWghts
        integer(kind=ik), allocatable,dimension(:)   :: lowIdxs
        integer(kind=ik), allocatable,dimension(:)   :: upIdxs
        integer(kind=ik), allocatable,dimension(:)   :: tblIdxs
        integer(kind=ik), allocatable,dimension(:,:) :: comIdxs
        integer, allocatable,dimension(:)   :: inrange
        
        type(type_table_lookup) :: table_lookup
    end type type_serial_lookup
    
    interface init
      module procedure type_serial_lookup_init_from_bin_file
    end interface init
   
    interface finalize 
      module procedure type_serial_lookup_finalize
    end interface finalize
    
    
    interface lookup
      module procedure type_serial_lookup_lookupImpl
    end interface lookup
    
    
contains    

subroutine type_serial_lookup_init_from_bin_file(descriptor_file_path,table_file_path,serial_lookup)
    use mo_table_lookup, only : load_LT
    implicit none
    type(type_serial_lookup),intent(inout) :: serial_lookup
    !    
    character(len=*), intent(in) :: descriptor_file_path
    character(len=*), intent(in) :: table_file_path
    !
    call type_serial_lookup_finalize(serial_lookup)
    call load_LT(descriptor_file_path,table_file_path,serial_lookup%table_lookup)
	
end subroutine type_serial_lookup_init_from_bin_file


subroutine type_serial_lookup_lookupImpl(serial_lookup,lookfor,interpVals,beyond_limits_policy)
    use mo_table_lookup 
    implicit none
    !
    type(type_serial_lookup),intent(inout) :: serial_lookup    
    !
    real(kind=rk),allocatable,dimension(:), intent(in) :: lookfor
    !
    real(kind=rk),allocatable,dimension(:), intent(out) :: interpVals
    integer,allocatable,dimension(:), intent(in), optional :: beyond_limits_policy
    integer :: i 
    !
    call type_table_lookup_find_surrounding_indices(                     &
	    serial_lookup%table_lookup,lookfor,serial_lookup%lowIdxs,         &
        serial_lookup%upIdxs,serial_lookup%lowWghts,serial_lookup%inrange)  


    call type_table_lookup_find_interpolation_weights(                  &
	    serial_lookup%lowIdxs,serial_lookup%upIdxs,serial_lookup%lowWghts,&
        serial_lookup%comIdxs,serial_lookup%interpWghts)
       
    call type_table_lookup_find_table_indices(                           &
	    serial_lookup%table_lookup,serial_lookup%comIdxs,serial_lookup%tblIdxs)
    
    call interpolate(serial_lookup%table_lookup,serial_lookup%tblIdxs,serial_lookup%   &
       interpWghts,interpVals) 
	   
	if (present(beyond_limits_policy)) then 
	    ! by default it all(beyond_limits_policy==0) is true  
	    if (size(beyond_limits_policy,1) .ne. serial_lookup%table_lookup%dimsCount) then 
		    write(*,*) " wrorn dimensions of beyond_limits_policy. Will stop"
			call abort()
		end if 
	    do i=1,serial_lookup%table_lookup%dimsCount
		    if (beyond_limits_policy(i) == 1) then 
                if (serial_lookup%inrange(i) == -1) interpVals= 0.
      		end if  
		end do 
		
	end if 
	
end subroutine type_serial_lookup_lookupImpl

subroutine type_serial_lookup_finalize(serial_lookup)
    use mo_table_lookup, only : tble_finalize => finalize 
    implicit none 
    type(type_serial_lookup),intent(inout) :: serial_lookup
    !
    if (allocated(serial_lookup%lowWghts   )) deallocate(serial_lookup%lowWghts   )
    if (allocated(serial_lookup%interpWghts)) deallocate(serial_lookup%interpWghts)
    if (allocated(serial_lookup%lowIdxs    )) deallocate(serial_lookup%lowIdxs    )
    if (allocated(serial_lookup%upIdxs     )) deallocate(serial_lookup%upIdxs     )
    if (allocated(serial_lookup%tblIdxs    )) deallocate(serial_lookup%tblIdxs    )
    if (allocated(serial_lookup%comIdxs    )) deallocate(serial_lookup%comIdxs    )
    if (allocated(serial_lookup%inrange    )) deallocate(serial_lookup%inrange    )
    call tble_finalize(serial_lookup%table_lookup)
end subroutine type_serial_lookup_finalize
end module mo_serial_lookup
