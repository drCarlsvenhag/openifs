!Need namechange

module mo_kind_LT

  use mo_kind, only : JPRD
  implicit none
  public

  integer, parameter :: rk = JPRD
  integer, parameter :: ik = selected_int_kind(9)

end module mo_kind_LT
