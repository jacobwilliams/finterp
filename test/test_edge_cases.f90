!*****************************************************************************************
!
!> Unit tests for degenerate inputs (empty and single-point abscissa vectors).

    program edge_case_test

    use linear_interpolation_module, wp => finterp_rk

    implicit none

    type(linear_interp_1d)  :: l1
    type(linear_interp_2d)  :: l2
    type(linear_interp_3d)  :: l3
    type(linear_interp_6d)  :: l6
    type(nearest_interp_1d) :: n1
    type(nearest_interp_2d) :: n2

    real(wp),dimension(3),parameter :: x3 = [1.0_wp,2.0_wp,3.0_wp]
    real(wp),dimension(1),parameter :: x1 = [5.0_wp]
    real(wp),dimension(0)           :: x0
    real(wp),dimension(3,1)         :: f31
    real(wp),dimension(1,3)         :: f13
    real(wp),dimension(3,3,1)       :: f331
    real(wp),dimension(3,3,3,3,3,1) :: f6
    real(wp),dimension(1)           :: f1
    real(wp),dimension(0)           :: f0
    real(wp) :: val
    integer :: iflag
    logical :: failed

    failed = .false.
    f31  = 1.0_wp
    f13  = 1.0_wp
    f331 = 1.0_wp
    f6   = 1.0_wp
    f1   = 7.0_wp

    ! linear: a single point on any axis must be rejected
    call l1%initialize(x1,f1,iflag);                       call expect('linear 1d, size(x)=1', iflag, 100)
    call l2%initialize(x3,x1,f31,iflag);                   call expect('linear 2d, size(y)=1', iflag, 100)
    call l2%initialize(x1,x3,f13,iflag);                   call expect('linear 2d, size(x)=1', iflag, 100)
    call l3%initialize(x3,x3,x1,f331,iflag);               call expect('linear 3d, size(z)=1', iflag, 100)
    call l6%initialize(x3,x3,x3,x3,x3,x1,f6,iflag);        call expect('linear 6d, size(s)=1', iflag, 100)

    ! empty arrays must be rejected for both linear and nearest
    call l1%initialize(x0,f0,iflag);                       call expect('linear 1d, empty x',  iflag, 200)
    call n1%initialize(x0,f0,iflag);                       call expect('nearest 1d, empty x', iflag, 200)

    ! nearest: a single point is valid on any axis
    call n1%initialize(x1,f1,iflag);                       call expect('nearest 1d, size(x)=1', iflag, 0)
    call n1%evaluate(100.0_wp,val,iflag)
    if (val /= 7.0_wp) call fail('nearest 1d, size(x)=1 evaluate')
    call n2%initialize(x3,x1,f31,iflag);                   call expect('nearest 2d, size(y)=1', iflag, 0)
    call n2%evaluate(2.2_wp,-3.0_wp,val,iflag)
    if (val /= 1.0_wp) call fail('nearest 2d, size(y)=1 evaluate')

    if (failed) then
        error stop ' ** test failed ** : one or more edge case checks failed'
    else
        write(*,*) ' ** test passed ** '
    end if

    contains

        subroutine expect(name, got, want)
        character(len=*),intent(in) :: name
        integer,intent(in) :: got, want
        if (got /= want) then
            write(*,'(A,": istat=",I0," (expected ",I0,")")') name, got, want
            failed = .true.
        else
            write(*,'(A,": ok")') name
        end if
        end subroutine expect

        subroutine fail(name)
        character(len=*),intent(in) :: name
        write(*,'(A,": FAILED")') name
        failed = .true.
        end subroutine fail

    end program edge_case_test
!*****************************************************************************************
