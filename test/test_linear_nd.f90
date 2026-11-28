!*****************************************************************************************
!
!> Unit tests for 1d-6d linear interpolation and extrapolation.
!
!  Each axis has its own non-uniform grid with a different number of points.
!  The test function is multilinear (linear in each variable separately) with
!  different coefficients for each variable and for each product of variables.
!  Linear interpolation reproduces such a function exactly (up to roundoff),
!  both inside the grid and when extrapolating, and because it is not symmetric,
!  mixing up axes, grid corners, or weights gives a wrong answer.
!  Query points include the grid points, points inside each interval, and
!  points outside the grid on both sides. They are visited in a scrambled
!  order so that the interval search is exercised.

    program linear_nd_test

    use linear_interpolation_module, wp => finterp_rk

    implicit none

    type :: axis_t
        real(wp),dimension(:),allocatable :: g   !! grid points
        real(wp),dimension(:),allocatable :: xq  !! query points
    end type axis_t

    integer,parameter :: ntrials = 5000  !! number of query combinations per dimension
    integer,dimension(6),parameter :: base_stride = [7,11,13,17,19,23]
    real(wp),parameter :: tol = 1.0e4_wp * epsilon(1.0_wp)  !! relative error tolerance

    type(axis_t),dimension(6) :: ax
    type(linear_interp_1d) :: s1
    type(linear_interp_2d) :: s2
    type(linear_interp_3d) :: s3
    type(linear_interp_4d) :: s4
    type(linear_interp_5d) :: s5
    type(linear_interp_6d) :: s6
    integer,dimension(6) :: n  !! number of grid points on each axis
    real(wp),dimension(6) :: xv, val, errmax
    real(wp) :: err
    integer,dimension(6) :: iflag, istat, nfail, stride
    integer :: a, d, t

    call set_axis(ax(1), [-1.0_wp, -0.3_wp, 0.2_wp, 1.1_wp, 2.0_wp])
    call set_axis(ax(2), [0.0_wp, 0.5_wp, 0.6_wp, 1.5_wp, 2.5_wp, 3.0_wp])
    call set_axis(ax(3), [-2.0_wp, 0.0_wp, 1.0_wp])
    call set_axis(ax(4), [0.1_wp, 0.4_wp, 0.9_wp, 1.6_wp])
    call set_axis(ax(5), [-0.5_wp, 0.25_wp, 1.0_wp, 1.1_wp, 1.75_wp, 2.5_wp, 4.0_wp])
    call set_axis(ax(6), [1.0_wp, 1.5_wp, 3.0_wp])
    do a=1,6
        n(a) = size(ax(a)%g)
    end do

    call s1%initialize(ax(1)%g, tabulate(1), iflag(1))
    call s2%initialize(ax(1)%g, ax(2)%g, &
                       reshape(tabulate(2), n(1:2)), iflag(2))
    call s3%initialize(ax(1)%g, ax(2)%g, ax(3)%g, &
                       reshape(tabulate(3), n(1:3)), iflag(3))
    call s4%initialize(ax(1)%g, ax(2)%g, ax(3)%g, ax(4)%g, &
                       reshape(tabulate(4), n(1:4)), iflag(4))
    call s5%initialize(ax(1)%g, ax(2)%g, ax(3)%g, ax(4)%g, ax(5)%g, &
                       reshape(tabulate(5), n(1:5)), iflag(5))
    call s6%initialize(ax(1)%g, ax(2)%g, ax(3)%g, ax(4)%g, ax(5)%g, ax(6)%g, &
                       reshape(tabulate(6), n(1:6)), iflag(6))
    if (any(iflag/=0)) then
        write(*,*) 'initialization flags: ', iflag
        error stop 'linear nd test failed: initialization error'
    end if

    ! a stride coprime with the number of query points visits all of them, out of order
    do a=1,6
        stride(a) = coprime_stride(base_stride(a), size(ax(a)%xq))
    end do

    nfail  = 0
    errmax = 0.0_wp
    do t=1,ntrials

        do a=1,6
            xv(a) = ax(a)%xq(mod((t-1)*stride(a) + (a-1), size(ax(a)%xq)) + 1)
        end do

        call s1%evaluate(xv(1),                                    val(1), istat(1))
        call s2%evaluate(xv(1),xv(2),                              val(2), istat(2))
        call s3%evaluate(xv(1),xv(2),xv(3),                        val(3), istat(3))
        call s4%evaluate(xv(1),xv(2),xv(3),xv(4),                  val(4), istat(4))
        call s5%evaluate(xv(1),xv(2),xv(3),xv(4),xv(5),            val(5), istat(5))
        call s6%evaluate(xv(1),xv(2),xv(3),xv(4),xv(5),xv(6),      val(6), istat(6))

        do d=1,6
            err = abs(val(d)-fun(xv(1:d))) / max(1.0_wp, abs(fun(xv(1:d))))
            errmax(d) = max(errmax(d), err)
            if (istat(d)/=0 .or. err>tol) then
                nfail(d) = nfail(d) + 1
                if (nfail(d)<=5) write(*,*) d,'D: x=',xv(1:d),' istat=',istat(d),&
                                             ' got',val(d),' expected',fun(xv(1:d))
            end if
        end do

    end do

    do d=1,6
        write(*,'(I0,"D linear: ",I0," of ",I0," queries wrong, max relative error ",ES10.3)') &
            d, nfail(d), ntrials, errmax(d)
    end do
    if (any(nfail/=0)) error stop ' ** test failed ** : linear nd'
    write(*,*) ' ** test passed ** '

    contains

        pure real(wp) function fun(v)
        !! multilinear test function with a different coefficient for every term
        real(wp),dimension(:),intent(in) :: v
        integer :: k, l
        fun = 1.0_wp
        do k=1,size(v)
            fun = fun + real(k,wp)*v(k)
            do l=k+1,size(v)
                fun = fun + (0.5_wp*k - 0.3_wp*l)*v(k)*v(l)
            end do
        end do
        fun = fun + 0.1_wp*product(v)
        end function fun

        function tabulate(d) result(fv)
        !! `fun` on the grid of the first `d` axes, flattened in column-major order
        integer,intent(in) :: d
        real(wp),dimension(:),allocatable :: fv
        integer :: lin, rem, k
        real(wp),dimension(6) :: v
        allocate(fv(product(n(1:d))))
        do lin=1,size(fv)
            rem = lin-1
            do k=1,d
                v(k) = ax(k)%g(mod(rem,n(k))+1)
                rem  = rem/n(k)
            end do
            fv(lin) = fun(v(1:d))
        end do
        end function tabulate

        subroutine set_axis(ax,g)
        !! set the grid and the query points
        type(axis_t),intent(out) :: ax
        real(wp),dimension(:),intent(in) :: g
        integer :: i, m
        real(wp) :: span
        m    = size(g)
        span = g(m)-g(1)
        ax%g  = g
        ax%xq = [ g(1)-0.25_wp*span, g(1)-0.01_wp*span, &   ! extrapolate below
                  g(m)+0.01_wp*span, g(m)+0.25_wp*span, &   ! extrapolate above
                  g, &
                  ( g(i)+0.25_wp*(g(i+1)-g(i)), &
                    g(i)+0.50_wp*(g(i+1)-g(i)), &
                    g(i)+0.90_wp*(g(i+1)-g(i)), i=1,m-1 ) ]
        end subroutine set_axis

        pure integer function coprime_stride(s,m)
        !! smallest stride `>= s` that has no common factor with `m`
        integer,intent(in) :: s, m
        coprime_stride = s
        do while (gcd(coprime_stride,m)/=1)
            coprime_stride = coprime_stride + 1
        end do
        end function coprime_stride

        pure integer function gcd(a,b)
        integer,intent(in) :: a, b
        integer :: x, y, tmp
        x = a; y = b
        do while (y/=0)
            tmp = mod(x,y); x = y; y = tmp
        end do
        gcd = x
        end function gcd

    end program linear_nd_test
!*****************************************************************************************
