!*****************************************************************************************
!
!> Unit tests for error handling and object lifecycle:
!
!  * degenerate inputs (empty and single-point abscissa vectors),
!  * abscissa vectors that are not strictly increasing (error codes 1-6),
!  * abscissa vectors whose size does not match `f` (error codes 10-60),
!  * evaluating an interpolator that has not been initialized (`istat=-1`),
!  * re-initializing, destroying, and finalizing an interpolator.

    program edge_case_test

    use linear_interpolation_module, wp => finterp_rk

    implicit none

    type(linear_interp_1d)  :: l1
    type(linear_interp_2d)  :: l2
    type(linear_interp_3d)  :: l3
    type(linear_interp_6d)  :: l6
    type(nearest_interp_1d) :: n1
    type(nearest_interp_2d) :: n2
    type(nearest_interp_3d) :: n3

    real(wp),dimension(3),parameter :: x3 = [1.0_wp,2.0_wp,3.0_wp]
    real(wp),dimension(1),parameter :: x1 = [5.0_wp]
    real(wp),dimension(0)           :: x0
    real(wp),dimension(3,1)         :: f31
    real(wp),dimension(1,3)         :: f13
    real(wp),dimension(3,3,1)       :: f331
    real(wp),dimension(3,3,3)       :: f333
    real(wp),dimension(3,3,3,3,3,1) :: f6s
    real(wp),dimension(:,:,:,:,:,:),allocatable :: f6
    real(wp),dimension(1)           :: f1
    real(wp),dimension(0)           :: f0
    real(wp),dimension(3,6)         :: axes
    integer,dimension(6)            :: sh
    real(wp) :: val
    integer :: iflag, a, i
    logical :: failed
    character(len=64) :: label

    failed = .false.
    f31  = 1.0_wp
    f13  = 1.0_wp
    f331 = 1.0_wp
    f333 = 1.0_wp
    f6s  = 1.0_wp
    f1   = 7.0_wp

    ! linear: a single point on any axis must be rejected
    call l1%initialize(x1,f1,iflag);                       call expect('linear 1d, size(x)=1', iflag, 100)
    call l2%initialize(x3,x1,f31,iflag);                   call expect('linear 2d, size(y)=1', iflag, 100)
    call l2%initialize(x1,x3,f13,iflag);                   call expect('linear 2d, size(x)=1', iflag, 100)
    call l3%initialize(x3,x3,x1,f331,iflag);               call expect('linear 3d, size(z)=1', iflag, 100)
    call l6%initialize(x3,x3,x3,x3,x3,x1,f6s,iflag);       call expect('linear 6d, size(s)=1', iflag, 100)

    ! empty arrays must be rejected for both linear and nearest
    call l1%initialize(x0,f0,iflag);                       call expect('linear 1d, empty x',  iflag, 200)
    call n1%initialize(x0,f0,iflag);                       call expect('nearest 1d, empty x', iflag, 200)

    ! nearest: a single point is valid on any axis
    call n1%initialize(x1,f1,iflag);                       call expect('nearest 1d, size(x)=1', iflag, 0)
    call n1%evaluate(100.0_wp,val,iflag)
    call check_value('nearest 1d, size(x)=1 evaluate', val, 7.0_wp)
    call n2%initialize(x3,x1,f31,iflag);                   call expect('nearest 2d, size(y)=1', iflag, 0)
    call n2%evaluate(2.2_wp,-3.0_wp,val,iflag)
    call check_value('nearest 2d, size(y)=1 evaluate', val, 1.0_wp)

    ! abscissa vectors that are not strictly increasing: error code is the axis number
    allocate(f6(3,3,3,3,3,3)); f6 = 1.0_wp
    do a=1,6
        axes = spread(x3,2,6)
        axes(:,a) = [1.0_wp,2.0_wp,2.0_wp]   ! repeated value on axis `a`
        call l6%initialize(axes(:,1),axes(:,2),axes(:,3),axes(:,4),axes(:,5),axes(:,6),f6,iflag)
        write(label,'("linear 6d, axis ",I0," not increasing")') a
        call expect(trim(label), iflag, a)
    end do
    call l1%initialize([3.0_wp,2.0_wp,1.0_wp],x3,iflag);   call expect('linear 1d, decreasing x', iflag, 1)
    call n3%initialize(x3,x3,[1.0_wp,3.0_wp,2.0_wp],f333,iflag)
    call expect('nearest 3d, z not increasing', iflag, 3)

    ! abscissa vector sizes that do not match f: error code is 10 * the axis number
    do a=1,6
        sh = 3
        sh(a) = 4
        deallocate(f6)
        allocate(f6(sh(1),sh(2),sh(3),sh(4),sh(5),sh(6))); f6 = 1.0_wp
        call l6%initialize(x3,x3,x3,x3,x3,x3,f6,iflag)
        write(label,'("linear 6d, axis ",I0," size mismatch")') a
        call expect(trim(label), iflag, 10*a)
    end do
    call n1%initialize(x3,[1.0_wp,2.0_wp],iflag);          call expect('nearest 1d, size mismatch', iflag, 10)

    ! evaluating before initialize: istat=-1 and f=0, for all 12 classes
    call check_uninitialized()

    ! a failed initialize leaves the interpolator uninitialized,
    ! even if it was successfully initialized before
    call l1%initialize(x3,x3,iflag);                       call expect('linear 1d, valid', iflag, 0)
    call l1%initialize([1.0_wp,1.0_wp],[1.0_wp,1.0_wp],iflag)
    call expect('linear 1d, re-initialize with bad x', iflag, 1)
    call l1%evaluate(1.5_wp,val,iflag)
    call expect('linear 1d, evaluate after failed re-initialize', iflag, -1)

    ! re-initialize with a smaller grid after evaluating near the end of a larger one
    ! (the cached search index from the old grid must not be reused)
    call l1%initialize([(real(i,wp),i=1,10)],[(2.0_wp*i,i=1,10)],iflag)
    call expect('linear 1d, 10 points', iflag, 0)
    call l1%evaluate(9.5_wp,val,iflag)
    call check_value('linear 1d, 10 points evaluate', val, 19.0_wp)
    call l1%initialize([0.0_wp,1.0_wp,2.0_wp],[0.0_wp,10.0_wp,20.0_wp],iflag)
    call expect('linear 1d, re-initialize with 3 points', iflag, 0)
    call l1%evaluate(1.5_wp,val,iflag)
    call check_value('linear 1d, re-initialized evaluate', val, 15.0_wp)

    ! destroy: evaluate reports that the interpolator is not initialized
    call l1%destroy()
    call l1%evaluate(1.5_wp,val,iflag)
    call expect('linear 1d, evaluate after destroy', iflag, -1)
    call n1%destroy()
    call n1%evaluate(1.5_wp,val,iflag)
    call expect('nearest 1d, evaluate after destroy', iflag, -1)

    ! finalizers run when local interpolators go out of scope
    call finalize_locals()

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

        subroutine check_value(name, got, want)
        character(len=*),intent(in) :: name
        real(wp),intent(in) :: got, want
        if (got /= want) then
            write(*,'(A,": got ",G0," (expected ",G0,")")') name, got, want
            failed = .true.
        else
            write(*,'(A,": ok")') name
        end if
        end subroutine check_value

        subroutine check_uninitialized()
        !! evaluate every class without initializing it
        type(linear_interp_1d)  :: u1
        type(linear_interp_2d)  :: u2
        type(linear_interp_3d)  :: u3
        type(linear_interp_4d)  :: u4
        type(linear_interp_5d)  :: u5
        type(linear_interp_6d)  :: u6
        type(nearest_interp_1d) :: v1
        type(nearest_interp_2d) :: v2
        type(nearest_interp_3d) :: v3
        type(nearest_interp_4d) :: v4
        type(nearest_interp_5d) :: v5
        type(nearest_interp_6d) :: v6
        real(wp) :: f
        integer :: istat
        real(wp),parameter :: p = 1.5_wp
        call u1%evaluate(p,f,istat);                 call check_uninit('linear 1d',istat,f)
        call u2%evaluate(p,p,f,istat);               call check_uninit('linear 2d',istat,f)
        call u3%evaluate(p,p,p,f,istat);             call check_uninit('linear 3d',istat,f)
        call u4%evaluate(p,p,p,p,f,istat);           call check_uninit('linear 4d',istat,f)
        call u5%evaluate(p,p,p,p,p,f,istat);         call check_uninit('linear 5d',istat,f)
        call u6%evaluate(p,p,p,p,p,p,f,istat);       call check_uninit('linear 6d',istat,f)
        call v1%evaluate(p,f,istat);                 call check_uninit('nearest 1d',istat,f)
        call v2%evaluate(p,p,f,istat);               call check_uninit('nearest 2d',istat,f)
        call v3%evaluate(p,p,p,f,istat);             call check_uninit('nearest 3d',istat,f)
        call v4%evaluate(p,p,p,p,f,istat);           call check_uninit('nearest 4d',istat,f)
        call v5%evaluate(p,p,p,p,p,f,istat);         call check_uninit('nearest 5d',istat,f)
        call v6%evaluate(p,p,p,p,p,p,f,istat);       call check_uninit('nearest 6d',istat,f)
        end subroutine check_uninitialized

        subroutine check_uninit(name, istat, f)
        character(len=*),intent(in) :: name
        integer,intent(in) :: istat
        real(wp),intent(in) :: f
        call expect(name//', evaluate before initialize', istat, -1)
        call check_value(name//', evaluate before initialize returns 0', f, 0.0_wp)
        end subroutine check_uninit

        subroutine finalize_locals()
        !! initialize local interpolators; they are finalized on return
        type(linear_interp_1d)  :: t1
        type(linear_interp_2d)  :: t2
        type(linear_interp_3d)  :: t3
        type(linear_interp_4d)  :: t4
        type(linear_interp_5d)  :: t5
        type(linear_interp_6d)  :: t6
        type(nearest_interp_3d) :: w3
        real(wp),dimension(3,3,3,3,3,3) :: g6
        integer :: ist(7)
        g6 = 1.0_wp
        call t1%initialize(x3,g6(:,1,1,1,1,1),ist(1))
        call t2%initialize(x3,x3,g6(:,:,1,1,1,1),ist(2))
        call t3%initialize(x3,x3,x3,g6(:,:,:,1,1,1),ist(3))
        call t4%initialize(x3,x3,x3,x3,g6(:,:,:,:,1,1),ist(4))
        call t5%initialize(x3,x3,x3,x3,x3,g6(:,:,:,:,:,1),ist(5))
        call t6%initialize(x3,x3,x3,x3,x3,x3,g6,ist(6))
        call w3%initialize(x3,x3,x3,g6(:,:,:,1,1,1),ist(7))
        call expect('initialize local interpolators', maxval(abs(ist)), 0)
        end subroutine finalize_locals

    end program edge_case_test
!*****************************************************************************************
