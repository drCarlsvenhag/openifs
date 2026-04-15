module mo_serial_lookup
    use mo_kind_LT
    use mo_table_lookup
    use mo_debug_LT
    use mo_runtime, only : abort

    implicit none

    public :: init
    public :: lookup
    public :: finalize
    public :: type_serial_lookup

    private

    type type_serial_lookup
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

    type(type_serial_lookup), intent(inout) :: serial_lookup
    character(len=*), intent(in) :: descriptor_file_path
    character(len=*), intent(in) :: table_file_path

    call type_serial_lookup_finalize(serial_lookup)
    call load_LT(descriptor_file_path, table_file_path, serial_lookup%table_lookup)

end subroutine type_serial_lookup_init_from_bin_file


subroutine type_serial_lookup_lookupImpl(serial_lookup,lookfor,interpVals,beyond_limits_policy)
    use mo_table_lookup
    implicit none

    type(type_serial_lookup),intent(inout) :: serial_lookup    
    real(kind=rk), dimension(:), intent(in) :: lookfor
    real(kind=rk), allocatable, dimension(:), intent(out) :: interpVals
    integer, dimension(:), intent(in), optional :: beyond_limits_policy

    real(kind=rk), allocatable    :: lowWghts(:)
    real(kind=rk), allocatable    :: interpWghts(:)
    integer(kind=ik), allocatable :: lowIdxs(:), upIdxs(:), tblIdxs(:)
    integer(kind=ik), allocatable :: comIdxs(:,:)
    integer, allocatable          :: inrange(:)

    integer :: i

    call type_table_lookup_find_surrounding_indices( &
        serial_lookup%table_lookup, lookfor, lowIdxs, upIdxs, lowWghts, inrange)

    call type_table_lookup_find_interpolation_weights( &
        lowIdxs, upIdxs, lowWghts, comIdxs, interpWghts)

    call type_table_lookup_find_table_indices( &
        serial_lookup%table_lookup, comIdxs, tblIdxs)

    call interpolate(serial_lookup%table_lookup, tblIdxs, interpWghts, interpVals)

    if (present(beyond_limits_policy)) then
        if (size(beyond_limits_policy,1) /= serial_lookup%table_lookup%dimsCount) then
            write(*,*) 'Wrong dimensions of beyond_limits_policy. Will stop.'
            call abort()
        end if

        do i=1,serial_lookup%table_lookup%dimsCount
            if (beyond_limits_policy(i) == 1) then
                if (inrange(i) == -1) interpVals = 0._rk
            end if
        end do
    end if

    if (allocated(lowWghts))    deallocate(lowWghts)
    if (allocated(interpWghts)) deallocate(interpWghts)
    if (allocated(lowIdxs))     deallocate(lowIdxs)
    if (allocated(upIdxs))      deallocate(upIdxs)
    if (allocated(tblIdxs))     deallocate(tblIdxs)
    if (allocated(comIdxs))     deallocate(comIdxs)
    if (allocated(inrange))     deallocate(inrange)

end subroutine type_serial_lookup_lookupImpl


subroutine type_serial_lookup_finalize(serial_lookup)
       use mo_table_lookup, only : tble_finalize => finalize
       implicit none

       type(type_serial_lookup), intent(inout) :: serial_lookup

       call tble_finalize(serial_lookup%table_lookup)
end subroutine type_serial_lookup_finalize

end module mo_serial_lookup
