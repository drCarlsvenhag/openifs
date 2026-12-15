module mo_table_lookup
    use mo_kind_LT
    use mo_debug_LT
    implicit none

    private

    public :: load_LT
    public :: type_table_lookup
    public :: interpolate
    public :: finalize

    public :: type_table_lookup_find_table_index
    public :: type_table_lookup_find_nearest_index
    public :: type_table_lookup_find_surrounding_indices
    public :: type_table_lookup_find_table_indices
    public :: type_table_lookup_find_interpolation_weights

    type type_table_lookup
        real(kind=rk), allocatable, dimension(:,:) :: tbl
        real(kind=rk), allocatable, dimension(:)   :: minVals, maxVals
        real(kind=rk), allocatable, dimension(:)   :: steps
        real(kind=rk), allocatable, dimension(:)   :: log10steps
        integer(kind=ik), allocatable, dimension(:):: idims
        logical, allocatable, dimension(:)         :: isLog10
        integer(kind=ik)                           :: dimsCount
        character(len=20), dimension(:), allocatable :: varNames
        character(len=20), dimension(:), allocatable :: units
        integer(kind=ik)                           :: varsCount
        integer(kind=ik)                           :: valuesCount
    end type type_table_lookup

    interface load_LT
        module procedure load_from_bin_file
    end interface load_LT

    interface interpolate
        module procedure type_table_lookup_interpolate
    end interface interpolate

    interface finalize
        module procedure type_table_lookup_finialize
    end interface finalize

    real(kind=rk), parameter :: myEpsilon = 1.E-20_rk

contains

subroutine ensure_alloc_int_1d(a, n)
    integer, allocatable, intent(inout) :: a(:)
    integer, intent(in) :: n
    if (.not. allocated(a)) then
        allocate(a(n))
    else if (size(a) /= n) then
        deallocate(a)
        allocate(a(n))
    end if
end subroutine ensure_alloc_int_1d

subroutine ensure_alloc_ik_1d(a, n)
    integer(kind=ik), allocatable, intent(inout) :: a(:)
    integer, intent(in) :: n
    if (.not. allocated(a)) then
        allocate(a(n))
    else if (size(a) /= n) then
        deallocate(a)
        allocate(a(n))
    end if
end subroutine ensure_alloc_ik_1d

subroutine ensure_alloc_rk_1d(a, n)
    real(kind=rk), allocatable, intent(inout) :: a(:)
    integer, intent(in) :: n
    if (.not. allocated(a)) then
        allocate(a(n))
    else if (size(a) /= n) then
        deallocate(a)
        allocate(a(n))
    end if
end subroutine ensure_alloc_rk_1d

subroutine ensure_alloc_ik_2d(a, n1, n2)
    integer(kind=ik), allocatable, intent(inout) :: a(:,:)
    integer, intent(in) :: n1, n2
    if (.not. allocated(a)) then
        allocate(a(n1,n2))
    else if (size(a,1) /= n1 .or. size(a,2) /= n2) then
        deallocate(a)
        allocate(a(n1,n2))
    end if
end subroutine ensure_alloc_ik_2d

subroutine type_table_lookup_finialize(table_lookup)
    implicit none
    type(type_table_lookup), intent(inout) :: table_lookup

    if (debug) write(*,*) '==== Entering type_table_lookup_finialize ===='

    if (allocated(table_lookup%tbl))        deallocate(table_lookup%tbl)
    if (allocated(table_lookup%minVals))    deallocate(table_lookup%minVals)
    if (allocated(table_lookup%maxVals))    deallocate(table_lookup%maxVals)
    if (allocated(table_lookup%steps))      deallocate(table_lookup%steps)
    if (allocated(table_lookup%log10steps)) deallocate(table_lookup%log10steps)
    if (allocated(table_lookup%idims))      deallocate(table_lookup%idims)
    if (allocated(table_lookup%isLog10))    deallocate(table_lookup%isLog10)
    if (allocated(table_lookup%varNames))   deallocate(table_lookup%varNames)
    if (allocated(table_lookup%units))      deallocate(table_lookup%units)

end subroutine type_table_lookup_finialize


subroutine type_table_lookup_find_table_index(table_lookup,indices,tblIdx)
    implicit none
    type(type_table_lookup), intent(in) :: table_lookup
    integer(kind=ik), dimension(:), intent(in) :: indices
    integer(kind=ik), intent(out) :: tblIdx
    integer :: i,ml

    if (debug) write(*,*) '==== Entering type_table_lookup_Find_table_excact_value ===='

    tblIdx = indices(table_lookup%dimsCount)
    ml  = table_lookup%idims(table_lookup%dimsCount)

    do i = table_lookup%dimsCount-1,1,-1
        tblIdx = tblIdx + (indices(i)-1)*ml
        ml = ml*table_lookup%idims(i)
    enddo
end subroutine type_table_lookup_find_table_index


subroutine type_table_lookup_find_table_indices(table_lookup,comIdxs,tblIds)
    implicit none
    type(type_table_lookup), intent(in) :: table_lookup
    integer(kind=ik), dimension(:,:), intent(in) :: comIdxs
    integer(kind=ik), allocatable, dimension(:), intent(out) :: tblIds
    integer :: i,ml,k,n

    if (debug) write(*,*) '==== Entering type_table_lookup_find_table_indices ===='

    n = size(comIdxs,2)

    !call ensure_alloc_ik_1d(tblIds, n)
    ! type_table_lookup_find_table_indices
    if (allocated(tblIds)) deallocate(tblIds)
    allocate(tblIds(n))

    do k = 1,n
        tblIds(k) = comIdxs(table_lookup%dimsCount,k)
        ml = table_lookup%idims(table_lookup%dimsCount)
        do i = table_lookup%dimsCount-1,1,-1
            tblIds(k) = tblIds(k) + (comIdxs(i,k)-1)*ml
            ml = ml*table_lookup%idims(i)
        enddo
    enddo

    if (debug) then
        write(*,*) 'Found table indices   ',tblIds
        write(*,*) '===='
    end if
end subroutine type_table_lookup_find_table_indices


subroutine type_table_lookup_find_nearest_index(table_lookup,lookfor,indices,inrange)
    implicit none
    type(type_table_lookup), intent(in) :: table_lookup
    real(kind=rk), dimension(:), intent(in) :: lookfor
    integer, dimension(:), allocatable, intent(out) :: indices
    integer, dimension(:), allocatable, intent(out) :: inrange
    integer :: i
    real(kind=rk) :: zlookfor

    if (debug) write(*,*) '==== Entering type_table_lookup_find_nearest_index ===='

    !call ensure_alloc_int_1d(indices, table_lookup%dimsCount)
    !call ensure_alloc_int_1d(inrange, table_lookup%dimsCount)

    ! type_table_lookup_find_nearest_index
    if (allocated(indices)) deallocate(indices)
    if (allocated(inrange)) deallocate(inrange)
    allocate(indices(table_lookup%dimsCount))
    allocate(inrange(table_lookup%dimsCount))

    do i=1,table_lookup%dimsCount

        if (table_lookup%isLog10(i)) then
            zlookfor = log10(lookfor(i))
        else
            zlookfor = lookfor(i)
        end if

        if (table_lookup%idims(i) > 1) then
            if (table_lookup%minvals(i) > zlookfor) then
                inrange(i) = -1
                indices(i) = 1
            elseif (table_lookup%maxvals(i) < zlookfor) then
                inrange(i) = +1
                indices(i) = table_lookup%idims(i)
            else
                inrange(i) = 0
                indices(i) = nint((zlookfor-table_lookup%minVals(i))/table_lookup%steps(i)) + 1
            end if
        else
            inrange(i) = 0
            indices(i) = 1
        end if
    enddo
end subroutine type_table_lookup_find_nearest_index


subroutine type_table_lookup_find_surrounding_indices(table_lookup,lookfor,lowIdxs,upIdxs,lowWghts,inrange)
    implicit none
    type(type_table_lookup), intent(in) :: table_lookup
    real(kind=rk), dimension(:), intent(in) :: lookfor
    integer(kind=ik), allocatable, dimension(:), intent(inout) :: lowIdxs,upIdxs
    real(kind=rk), allocatable, dimension(:), intent(inout) :: lowWghts
    integer, allocatable, dimension(:), intent(inout) :: inrange
    integer :: i
    real(kind=rk) :: zlookfor
    real(kind=rk) :: zlowloc,znextlloc

    if (allocated(lowIdxs))   deallocate(lowIdxs)
    if (allocated(upIdxs))    deallocate(upIdxs)
    if (allocated(lowWghts))  deallocate(lowWghts)
    if (allocated(inrange))   deallocate(inrange)

    allocate(lowIdxs(table_lookup%dimsCount))
    allocate(upIdxs(table_lookup%dimsCount))
    allocate(lowWghts(table_lookup%dimsCount))
    allocate(inrange(table_lookup%dimsCount))

    if (debug) then
        write(*,*) '==== Find ===='
        write(*,*) 'minVals     ',table_lookup%minVals
        write(*,*) 'maxVals     ',table_lookup%maxVals
        write(*,*) 'steps       ',table_lookup%steps
        write(*,*) 'lookfor     ',lookfor
        write(*,*) '===='
    end if

    do i=1,table_lookup%dimsCount

        !if (table_lookup%isLog10(i)) then
        !    zlookfor = log10(lookfor(i))
        !else
        !    zlookfor = lookfor(i)
        !end if
        if (table_lookup%isLog10(i)) then
          if (lookfor(i) <= 0._rk) then
            inrange(i)  = -1
            lowIdxs(i)  = 1
            upIdxs(i)   = 1
            lowWghts(i) = 1._rk
            cycle
          else
            zlookfor = log10(lookfor(i))
          end if
        else
          zlookfor = lookfor(i)
        end if

        if (table_lookup%idims(i) > 1) then
            if (table_lookup%minvals(i) > zlookfor) then
                inrange(i)  = -1
                lowIdxs(i)  = 1
                upIdxs(i)   = 1
                lowWghts(i) = 1._rk
            elseif (table_lookup%maxvals(i) < zlookfor) then
                inrange(i)  = +1
                lowIdxs(i)  = table_lookup%idims(i)
                upIdxs(i)   = table_lookup%idims(i)
                lowWghts(i) = 1._rk
            else
                inrange(i) = 0
                lowIdxs(i) = floor((zlookfor-table_lookup%minVals(i))/table_lookup%steps(i)) + 1
                if (lowIdxs(i) < table_lookup%idims(i)) then
                    if (table_lookup%isLog10(i)) then
                        zlowloc     = 10._rk**(table_lookup%minVals(i) + ((lowIdxs(i)-1)*table_lookup%steps(i)))
                        znextlloc   = 10._rk**(table_lookup%minVals(i) + ((lowIdxs(i)  )*table_lookup%steps(i)))
                        lowWghts(i) = 1._rk - (lookfor(i) - zlowloc)/(znextlloc - zlowloc)
                    else
                        lowWghts(i) = 1._rk - &
                            (lookfor(i) - (table_lookup%minVals(i) + ((lowIdxs(i)-1)*table_lookup%steps(i)))) / &
                            (table_lookup%steps(i))
                    end if
                    upIdxs(i) = lowIdxs(i) + 1
                else
                    upIdxs(i) = lowIdxs(i)
                    lowWghts(i) = 1._rk
                end if
            end if
        else
            inrange(i)  = 0
            lowIdxs(i)  = 1
            upIdxs(i)   = 1
            lowWghts(i) = 1._rk
        end if
    end do

    if (debug) then
        write(*,*) 'lowIdxs    ',lowIdxs
        write(*,*) 'upIdxs     ',upIdxs
        write(*,*) 'lowWghts   ',lowWghts
        write(*,*) 'inrange    ',inrange
        write(*,*) '===='
    end if
end subroutine type_table_lookup_find_surrounding_indices


subroutine load_from_bin_file(descriptor_file_path,table_bin_file_path,table_lookup)
   use, intrinsic :: iso_fortran_env, only : int64
   use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
   implicit none
   character(len=*), intent(in):: descriptor_file_path
   character(len=*), intent(in):: table_bin_file_path
   type(type_table_lookup), intent(out) :: table_lookup
   integer :: i, descriptor_unit, binary_unit
   integer(int64) :: binary_size, expected_count
   character(len=512) :: message
   character(len=:), allocatable :: path
   character(len=200) :: bin_file_path_in_desc
   character(len=200) :: ctemp
   real*4 , allocatable :: temp(:,:)
   integer :: i_conv, j_conv
   integer(kind=4) :: raw4
   integer(kind=4), parameter :: expmask  = int(Z'7F800000', kind=4)
   integer(kind=4), parameter :: fracmask = int(Z'007FFFFF', kind=4)
   integer(kind=4) :: raw4swap
   real(kind=4)    :: tmp4
   character(len=4) :: c4

   if (debug) write(*,*) '==== Entering load_from_text_file ===='

   path = descriptor_file_path
   open(newunit=descriptor_unit,file=path,status="old",action="read",err=900,iomsg=message)

   call type_table_lookup_finialize(table_lookup)

   read(descriptor_unit,*,err=900,end=900,iomsg=message)
   read(descriptor_unit,*,err=900,end=900,iomsg=message) table_lookup%varsCount
   message = 'expected one rate variable in the CLUST descriptor'
   if (table_lookup%varsCount /= 1) go to 900
   read(descriptor_unit,*,err=900,end=900,iomsg=message)
   do i=1,table_lookup%varsCount
     read(descriptor_unit,*,err=900,end=900,iomsg=message)
   end do

   read(descriptor_unit,*,err=900,end=900,iomsg=message)
   do i=1,table_lookup%varsCount
     read(descriptor_unit,*,err=900,end=900,iomsg=message) ctemp
     if (debug) write(*,*) trim(ctemp)
   end do

   read(descriptor_unit,*,err=900,end=900,iomsg=message)
   read(descriptor_unit,*,err=900,end=900,iomsg=message) table_lookup%dimsCount

   message = 'expected five input dimensions in the CLUST descriptor'
   if (table_lookup%dimsCount /= 5) go to 900
   allocate(table_lookup%idims(table_lookup%dimsCount))

   read(descriptor_unit,*,err=900,end=900,iomsg=message)
   do i=1,table_lookup%dimsCount
      read(descriptor_unit,*,err=900,end=900,iomsg=message) table_lookup%idims(i)
   enddo

   allocate(table_lookup%minVals(table_lookup%dimsCount))
   allocate(table_lookup%maxVals(table_lookup%dimsCount))
   allocate(table_lookup%steps(table_lookup%dimsCount))
   allocate(table_lookup%isLog10(table_lookup%dimsCount))
   allocate(table_lookup%varNames(table_lookup%dimsCount))
   allocate(table_lookup%units(table_lookup%dimsCount))

   read(descriptor_unit,*,err=900,end=900,iomsg=message)
   do i=1,table_lookup%dimsCount
      read(descriptor_unit,*,err=900,end=900,iomsg=message) table_lookup%varNames(i)
   enddo

   read(descriptor_unit,*,err=900,end=900,iomsg=message)
   do i=1,table_lookup%dimsCount
      read(descriptor_unit,*,err=900,end=900,iomsg=message) table_lookup%units(i)
   enddo

   read(descriptor_unit,*,err=900,end=900,iomsg=message)
   do i=1,table_lookup%dimsCount
      read(descriptor_unit,*,err=900,end=900,iomsg=message) table_lookup%minVals(i),table_lookup%maxVals(i)
   enddo

   do i=1,table_lookup%dimsCount
      message = 'invalid axis size or bounds in CLUST descriptor'
      if (.not. ieee_is_finite(table_lookup%minVals(i)) .or. &
          .not. ieee_is_finite(table_lookup%maxVals(i))) go to 900
      if (table_lookup%minVals(i) >= table_lookup%maxVals(i)) go to 900
      if (table_lookup%idims(i) < 2) go to 900
      table_lookup%steps(i) = (table_lookup%maxVals(i)-table_lookup%minVals(i))/(table_lookup%idims(i)-1)
   enddo

   read(descriptor_unit,*,err=900,end=900,iomsg=message)
   do i=1,table_lookup%dimsCount
      read(descriptor_unit,*,err=900,end=900,iomsg=message) table_lookup%isLog10(i)
   enddo

   read(descriptor_unit,*,err=900,end=900,iomsg=message)
   read(descriptor_unit,*,err=900,end=900,iomsg=message) bin_file_path_in_desc

   read(descriptor_unit,*,err=900,end=900,iomsg=message)
   read(descriptor_unit,*,err=900,end=900,iomsg=message) table_lookup%valuesCount

   message = 'table value count does not match the descriptor dimensions'
   expected_count = 1
   do i=1,table_lookup%dimsCount
      expected_count = expected_count*table_lookup%idims(i)
      if (expected_count > table_lookup%valuesCount) go to 900
   end do
   if (table_lookup%valuesCount /= expected_count) go to 900
   close(descriptor_unit)

   path = table_bin_file_path
   open(newunit=binary_unit,file=path,status="old",action="read",form="unformatted", &
        access="stream",err=900,iomsg=message)
   inquire(unit=binary_unit,size=binary_size,err=900,iomsg=message)
   message = 'binary size does not match the CLUST descriptor'
   if (binary_size /= 4_int64*table_lookup%valuesCount*table_lookup%varsCount) go to 900
   allocate(table_lookup%tbl(table_lookup%valuesCount,table_lookup%varsCount),stat=i,errmsg=message)
   if (i /= 0) go to 900
   allocate(temp(table_lookup%valuesCount,table_lookup%varsCount),stat=i,errmsg=message)
   if (i /= 0) go to 900
   read(binary_unit,err=900,end=900,iomsg=message) temp
   close(binary_unit)

   do j_conv = 1, table_lookup%varsCount
     do i_conv = 1, table_lookup%valuesCount
       raw4 = transfer(temp(i_conv,j_conv), raw4)

       c4 = transfer(raw4, c4)
       c4 = c4(4:4)//c4(3:3)//c4(2:2)//c4(1:1)
       raw4swap = transfer(c4, raw4swap)
       tmp4 = transfer(raw4swap, tmp4)

       !if (iand(raw4swap, expmask) == expmask) then
       !  write(4342,*) 'BADRAW_SWAP:', 'i=', i_conv, 'j=', j_conv, &
       !         'raw=', raw4, 'rawswap=', raw4swap, &
       !         'frac=', iand(raw4swap, fracmask)
       !end if

       table_lookup%tbl(i_conv,j_conv) = real(tmp4, kind=rk)

     end do
   end do
   deallocate(temp)

   if (debug) then
       write(*,*) '==== Loaded ===='
       write(*,*) 'bin file    ',trim(bin_file_path_in_desc)
       write(*,*) 'dimsCount   ',table_lookup%dimsCount
       write(*,*) 'indepVars Names   ',table_lookup%varNames
       write(*,*) 'indepVars Units   ',table_lookup%units
       write(*,*) 'idims       ',table_lookup%idims
       write(*,*) 'varsCount   ',table_lookup%varsCount
       write(*,*) 'valuesCount ',table_lookup%valuesCount
       write(*,*) 'minVals     ',table_lookup%minVals
       write(*,*) 'maxVals     ',table_lookup%maxVals
       write(*,*) 'isLog10     ',table_lookup%isLog10
       write(*,*) '===='
   endif

   return

900 write(*,'(A)') 'CLUST: cannot load '//path//': '//trim(message)
   call abort()
end subroutine load_from_bin_file


subroutine type_table_lookup_find_interpolation_weights(lowIdxs,upIdxs,lowWghts,comIdxs,interpWghts)
    implicit none
    integer(kind=ik), dimension(:), intent(in) :: lowIdxs,upIdxs
    real(kind=rk), dimension(:), intent(in) :: lowWghts
    integer(kind=ik), allocatable, dimension(:,:), intent(out) :: comIdxs
    real(kind=rk), allocatable, dimension(:), intent(out) :: interpWghts
    integer :: i,k,n,nout,nh,p,q
    logical :: islow

    if (debug) write(*,*) '==== Entering type_table_lookup_find_interpolation_weights ===='

    n = size(lowIdxs,1)
    nout = 2**n

    ! type_table_lookup_find_interpolation_weights
    if (allocated(interpWghts)) deallocate(interpWghts)
    if (allocated(comIdxs))     deallocate(comIdxs)
    allocate(interpWghts(nout))
    allocate(comIdxs(n, nout))

    interpWghts = 1._rk

    nh = nout/2
    do i=1,n
        isLow = .false.
        k = 0
        do p=1,nout/nh
            isLow = .not. isLow
            do q=1,nh
                k = k + 1
                if (isLow) then
                    comIdxs(i,k) = lowIdxs(i)
                    interpWghts(k) = interpWghts(k)*lowWghts(i)
                else
                    comIdxs(i,k) = upIdxs(i)
                    interpWghts(k) = interpWghts(k)*(1._rk - lowWghts(i))
                end if
            enddo
        enddo
        nh = nh / 2
    enddo

    if (debug) then
        write(*,*) 'interploation weights:',interpWghts
    end if
end subroutine type_table_lookup_find_interpolation_weights


subroutine type_table_lookup_interpolate(table_lookup,tblIdxs,interpWghts,interpVals)
    implicit none
    type(type_table_lookup), intent(in) :: table_lookup
    integer(kind=ik), dimension(:), intent(in) :: tblIdxs
    real(kind=rk), dimension(:), intent(in) :: interpWghts
    real(kind=rk), allocatable, dimension(:), intent(inout) :: interpVals
    integer :: k,nw,p

    if (debug) write(*,*) '==== Entering type_table_lookup_interpolate ===='

    !call ensure_alloc_rk_1d(interpVals, table_lookup%varsCount)
    ! type_table_lookup_interpolate
    if (allocated(interpVals)) deallocate(interpVals)
    allocate(interpVals(table_lookup%varsCount))


    nw = 2**table_lookup%dimsCount
    interpVals = 0._rk

    do p=1,table_lookup%varsCount
        do k=1,nw
            if (debug) then
               write(*,*) "var", p, "point", k, "location", tblIdxs(k), "value", table_lookup%tbl(tblIdxs(k),p)
            end if
            interpVals(p) = interpVals(p) + interpWghts(k)*table_lookup%tbl(tblIdxs(k),p)
        end do
    enddo
end subroutine type_table_lookup_interpolate

end module mo_table_lookup
