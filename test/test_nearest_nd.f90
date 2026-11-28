!*****************************************************************************************
!
!> Unit tests for 1d-6d nearest neighbor interpolation.
!
!  Each axis has its own non-uniform grid with a different number of points.
!  The tabulated value encodes the grid indices,
!  `f = (i-1) + 10*(j-1) + 100*(k-1) + ...`, so the expected answer is
!  known exactly for every query point. Query points include the grid points,
!  points inside each interval (including exact midpoints, which go to the
!  lower index), and points outside the grid on both sides. They are visited
!  in a scrambled order so that the interval search is exercised.

    program nearest_nd_test

    use linear_interpolation_module, wp => finterp_rk

    implicit none

    type :: axis_t
        real(wp),dimension(:),allocatable :: g   !! grid points
        real(wp),dimension(:),allocatable :: xq  !! query points
        integer,dimension(:),allocatable  :: iq  !! expected nearest index for each query point
    end type axis_t

    integer,parameter :: ntrials = 5000  !! number of query combinations per dimension
    integer,dimension(6),parameter :: base_stride = [7,11,13,17,19,23]

    type(axis_t),dimension(6) :: ax
    type(nearest_interp_1d) :: s1
    type(nearest_interp_2d) :: s2
    type(nearest_interp_3d) :: s3
    type(nearest_interp_4d) :: s4
    type(nearest_interp_5d) :: s5
    type(nearest_interp_6d) :: s6
    real(wp),dimension(:,:,:,:,:,:),allocatable :: f6
    real(wp),dimension(6) :: xv, val
    integer,dimension(6) :: iflag, istat, nfail, ii, stride
    integer :: a, d, t, i1, i2, i3, i4, i5, i6

    ! all grid values are exactly representable, so the interval midpoints are exact ties
    call set_axis(ax(1), [0.0_wp, 1.0_wp, 3.0_wp, 6.0_wp, 6.5_wp, 10.0_wp, 12.25_wp])
    call set_axis(ax(2), [-2.0_wp, -1.5_wp, 0.0_wp, 4.0_wp, 4.5_wp])
    call set_axis(ax(3), [0.5_wp, 2.0_wp])
    call set_axis(ax(4), [1.0_wp, 2.0_wp, 4.0_wp, 8.0_wp, 16.0_wp, 32.0_wp])
    call set_axis(ax(5), [-8.0_wp, -4.0_wp, -3.0_wp])
    call set_axis(ax(6), [0.0_wp, 0.25_wp, 0.5_wp, 2.0_wp, 3.0_wp, 3.5_wp, 7.0_wp, 9.0_wp])

    ! tabulate the 6d function. because index 1 contributes 0 to the code,
    ! the lower-dimensional tables are just slices of this one.
    allocate(f6(size(ax(1)%g),size(ax(2)%g),size(ax(3)%g),size(ax(4)%g),size(ax(5)%g),size(ax(6)%g)))
    do i6=1,size(f6,6)
     do i5=1,size(f6,5)
      do i4=1,size(f6,4)
       do i3=1,size(f6,3)
        do i2=1,size(f6,2)
         do i1=1,size(f6,1)
            f6(i1,i2,i3,i4,i5,i6) = code([i1,i2,i3,i4,i5,i6])
         end do
        end do
       end do
      end do
     end do
    end do

    call s1%initialize(ax(1)%g,                                             f6(:,1,1,1,1,1), iflag(1))
    call s2%initialize(ax(1)%g, ax(2)%g,                                    f6(:,:,1,1,1,1), iflag(2))
    call s3%initialize(ax(1)%g, ax(2)%g, ax(3)%g,                           f6(:,:,:,1,1,1), iflag(3))
    call s4%initialize(ax(1)%g, ax(2)%g, ax(3)%g, ax(4)%g,                  f6(:,:,:,:,1,1), iflag(4))
    call s5%initialize(ax(1)%g, ax(2)%g, ax(3)%g, ax(4)%g, ax(5)%g,         f6(:,:,:,:,:,1), iflag(5))
    call s6%initialize(ax(1)%g, ax(2)%g, ax(3)%g, ax(4)%g, ax(5)%g, ax(6)%g, f6,             iflag(6))
    if (any(iflag/=0)) then
        write(*,*) 'initialization flags: ', iflag
        error stop 'nearest neighbor nd test failed: initialization error'
    end if

    ! a stride coprime with the number of query points visits all of them, out of order
    do a=1,6
        stride(a) = coprime_stride(base_stride(a), size(ax(a)%xq))
    end do

    nfail = 0
    do t=1,ntrials

        do a=1,6
            associate (k => mod((t-1)*stride(a) + (a-1), size(ax(a)%xq)) + 1)
                xv(a) = ax(a)%xq(k)
                ii(a) = ax(a)%iq(k)
            end associate
        end do

        call s1%evaluate(xv(1),                                    val(1), istat(1))
        call s2%evaluate(xv(1),xv(2),                              val(2), istat(2))
        call s3%evaluate(xv(1),xv(2),xv(3),                        val(3), istat(3))
        call s4%evaluate(xv(1),xv(2),xv(3),xv(4),                  val(4), istat(4))
        call s5%evaluate(xv(1),xv(2),xv(3),xv(4),xv(5),            val(5), istat(5))
        call s6%evaluate(xv(1),xv(2),xv(3),xv(4),xv(5),xv(6),      val(6), istat(6))

        do d=1,6
            if (istat(d)/=0 .or. val(d)/=code(ii(1:d))) then
                nfail(d) = nfail(d) + 1
                if (nfail(d)<=5) write(*,*) d,'D: x=',xv(1:d),' istat=',istat(d),&
                                             ' got',val(d),' expected',code(ii(1:d))
            end if
        end do

    end do

    do d=1,6
        write(*,'(I0,"D nearest: ",I0," of ",I0," queries wrong")') d, nfail(d), ntrials
    end do
    if (any(nfail/=0)) error stop ' ** test failed ** : nearest neighbor nd'
    write(*,*) ' ** test passed ** '

    contains

        pure real(wp) function code(ii)
        !! function value that encodes the grid indices
        integer,dimension(:),intent(in) :: ii
        integer :: k
        code = 0.0_wp
        do k=1,size(ii)
            code = code + real((ii(k)-1)*10**(k-1),wp)
        end do
        end function code

        subroutine set_axis(ax,g)
        !! set the grid, the query points, and the expected nearest index for each one
        type(axis_t),intent(out) :: ax
        real(wp),dimension(:),intent(in) :: g
        integer :: i, n
        n = size(g)
        ax%g  = g
        ax%xq = [ g(1)-1.0_wp, g(n)+1.0_wp, g, &
                  ( g(i)+0.25_wp*(g(i+1)-g(i)), &
                    g(i)+0.50_wp*(g(i+1)-g(i)), &   ! exact tie: lower index wins
                    g(i)+0.75_wp*(g(i+1)-g(i)), i=1,n-1 ) ]
        ax%iq = [ 1, n, (i, i=1,n), (i, i, i+1, i=1,n-1) ]
        end subroutine set_axis

        pure integer function coprime_stride(s,n)
        !! smallest stride `>= s` that has no common factor with `n`
        integer,intent(in) :: s, n
        coprime_stride = s
        do while (gcd(coprime_stride,n)/=1)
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

    end program nearest_nd_test
!*****************************************************************************************
