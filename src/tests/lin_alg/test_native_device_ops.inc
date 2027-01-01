! Tests for one value type of test_native_device.F90, which defines the macros used here
! (`VT`: value type, `VCLS`, `VNAT`, `VPTR`: vector types, `MCLS`, `MNAT`, `DNAT`: matrix types)
IMPLICIT NONE
PRIVATE
INTEGER(i4), PARAMETER :: nvec_ops = 40 ! Number of vector operations
INTEGER(i4), PARAMETER :: nmat_ops = 14 ! Number of CRS matrix operations without offload
INTEGER(i4), PARAMETER :: nmat_dev = 3 ! Number of CRS matrix operations with offload
INTEGER(i4), PARAMETER :: ndense_ops = 14 ! Number of dense matrix operations without offload
INTEGER(i4), PARAMETER :: ndense_dev = 3 ! Number of dense matrix operations with offload
PUBLIC put, compare, test_vectors, test_vector_sizes, test_vector_transfers, test_gmres, near_check, test_matrices, test_dense, test_dense_factor
CONTAINS
! Value from a real number
ELEMENTAL FUNCTION val(x) RESULT(v)
REAL(r8), INTENT(in) :: x
VT :: v
#ifdef TEST_COMPLEX
v=CMPLX(x,0.25d0-0.5d0*x,c8)
#else
v=x
#endif
END FUNCTION val
! Are two arrays equal bit by bit? Values cannot be compared, as compilers may assume there are no NaNs
FUNCTION same(x,y) RESULT(eq)
VT, INTENT(in) :: x(:),y(:)
LOGICAL :: eq
eq=(SIZE(x)==SIZE(y))
IF(eq)eq=ALL(TRANSFER(x,[0_i8])==TRANSFER(y,[0_i8]))
END FUNCTION same
! Do two arrays agree to rounding, relative to the largest value? Products on the device are summed in another order
FUNCTION near(x,y) RESULT(eq)
VT, INTENT(in) :: x(:),y(:)
LOGICAL :: eq
INTEGER(i4) :: i
eq=(SIZE(x)==SIZE(y))
IF(.NOT.eq)RETURN
DO i=1,SIZE(x)
  eq=eq.AND.is_number(ABS(x(i)))
END DO
IF(eq.AND.(SIZE(x)>0))eq=(MAXVAL(ABS(x-y))<=1.d-13*MAXVAL(ABS(y)))
END FUNCTION near
! Fill with reproducible values that agree between processes
SUBROUTINE fill(r,seed)
CLASS(VCLS), INTENT(inout) :: r
INTEGER(i4), INTENT(in) :: seed
INTEGER(i4) :: i
VT, POINTER :: vals(:)
ALLOCATE(vals(r%n))
DO i=1,r%n
  vals(i)=val(1.5d0+SIN(0.37d0*i+seed))
END DO
CALL r%restore_local(vals)
DEALLOCATE(vals)
END SUBROUTINE fill
! Fill `x` and reference `r` with the same values and leave the copies of `x` in one of 4 states:
! no device copy (0), host stale (1), both current (2), device stale (3)
SUBROUTINE put(x,r,seed,state)
CLASS(VCLS), POINTER, INTENT(inout) :: x,r
INTEGER(i4), INTENT(in) :: seed,state
VT, POINTER, CONTIGUOUS :: vd(:)
CALL fill(r,seed)
IF(state==3)CALL fill(x,seed+100)
IF(state<=2)CALL x%copy(r)
IF(state==1)CALL x%scale(val1(0.5d0))
SELECT TYPE(x)
CLASS IS(VNAT)
  IF(state==1)THEN
    CALL x%borrow_device(vd,OFT_ACCESS_READWRITE)
    CALL k_scale(x%n,2.d0,vd)
    CALL x%release_device(vd,OFT_ACCESS_READWRITE)
  ELSE IF(state>1)THEN
    CALL x%borrow_device(vd,OFT_ACCESS_READ)
    CALL x%release_device(vd,OFT_ACCESS_READ)
  END IF
END SELECT
IF(state==3)CALL x%copy(r)
END SUBROUTINE put
! Scale factor without an imaginary part
FUNCTION val1(x) RESULT(v)
REAL(r8), INTENT(in) :: x
VT :: v
v=x
END FUNCTION val1
! Compare the device values, then the host values, of `x` with those of `r` (exactly, unless `rounding`)
SUBROUTINE compare(x,r,msg,rounding)
CLASS(VCLS), POINTER, INTENT(inout) :: x,r
CHARACTER(LEN=*), INTENT(in) :: msg
LOGICAL, OPTIONAL, INTENT(in) :: rounding
LOGICAL :: exact
VT, POINTER, CONTIGUOUS :: vd(:),vals(:),rvals(:)
exact=.TRUE.
IF(PRESENT(rounding))exact=.NOT.rounding
ALLOCATE(vals(x%n))
CALL r%borrow_local(rvals,OFT_ACCESS_READ)
IF(oft_env%use_gpu)THEN
  SELECT TYPE(x)
  CLASS IS(VNAT)
    CALL x%borrow_device(vd,OFT_ACCESS_READ)
    CALL k_copy(x%n,vd,vals)
    CALL x%release_device(vd,OFT_ACCESS_READ)
  END SELECT
  CALL check(MERGE(same(vals,rvals),near(vals,rvals),exact),msg//' (device values)')
END IF
DEALLOCATE(vals)
CALL x%borrow_local(vals,OFT_ACCESS_READ)
CALL check(MERGE(same(vals,rvals),near(vals,rvals),exact),msg//' (host values)')
CALL x%release_local(vals,OFT_ACCESS_READ,.FALSE.)
CALL r%release_local(rvals,OFT_ACCESS_READ,.FALSE.)
END SUBROUTINE compare
! Apply one operation to `x`, and return any scalar result
SUBROUTINE vec_op(iop,x,y,z,s,name)
INTEGER(i4), INTENT(in) :: iop
CLASS(VCLS), POINTER, INTENT(inout) :: x,y,z
VT, INTENT(out) :: s
CHARACTER(LEN=*), INTENT(out) :: name
INTEGER(i4) :: i
VT :: s2(2),c(2),s19(19),c19(19)
TYPE(VPTR) :: list(2),list19(19)
VT, POINTER :: vals(:)
VT, POINTER, CONTIGUOUS :: bvals(:)
NULLIFY(vals,bvals)
s=0.d0
c=[val(0.7d0),val(-0.4d0)]
list(1)%f=>y
list(2)%f=>z
DO i=1,19 ! More vectors than one device kernel uses
  list19(i)%f=>list(1+MOD(i,2))%f
  c19(i)=val(0.1d0*i-1.d0)
END DO
SELECT CASE(iop)
CASE(1)
  name='set'
  CALL x%set(c(1))
CASE(2)
  name='set of a block'
  CALL x%set(c(1),iblock=2)
CASE(3)
  name='scale'
  CALL x%scale(c(1))
CASE(4)
  name='add of one vector'
  CALL x%add(c(1),c(2),y)
CASE(5)
  name='add of two vectors'
  CALL x%add(c(1),c(2),y,c(1),z)
CASE(6)
  name='mult'
  CALL x%mult(y)
CASE(7)
  name='mult with division'
  CALL x%mult(y,div_flag=.TRUE.)
CASE(8)
  name='copy'
  CALL x%copy(y)
CASE(9)
  name='maxpy'
  CALL x%maxpy(c,list,2)
CASE(10)
  name='dot'
  s=x%dot(y)
CASE(11)
  name='mdot'
  s2=x%mdot(list,2)
  s=s2(1)+2.d0*s2(2)
CASE(12)
  name='1-norm'
  s=x%norm(1)
CASE(13)
  name='2-norm'
  s=x%norm(2)
CASE(14)
  name='infinity norm'
  s=x%norm(3)
CASE(15)
  name='sum'
  s=x%sum()
CASE(16)
  name='get_local'
  CALL x%get_local(vals)
  s=SUM(vals)
CASE(17)
  name='get_local of a block'
  CALL x%get_local(vals,2)
  s=SUM(vals)
CASE(18)
  name='get_slice'
  CALL x%get_slice(vals)
  s=SUM(vals)
CASE(19)
  name='get_slice of a block'
  CALL x%get_slice(vals,3)
  s=SUM(vals)
CASE(20)
  name='restore_local'
  CALL y%get_local(vals)
  CALL x%restore_local(vals)
CASE(21)
  name='restore_local of a block'
  CALL y%get_local(vals,2)
  CALL x%restore_local(vals,2)
CASE(22)
  name='restore_local with add'
  CALL y%get_local(vals)
  CALL x%restore_local(vals,add=.TRUE.)
CASE(23)
  name='restore_local of blocks with add'
  DO i=1,x%nblocks
    CALL y%get_local(vals,i)
    CALL x%restore_local(vals,i,add=.TRUE.,wait=(i<x%nblocks))
    DEALLOCATE(vals)
  END DO
CASE(24)
  name='restore_slice'
  CALL y%get_slice(vals)
  CALL x%restore_slice(vals)
CASE(25)
  name='restore_slice of a block'
  CALL y%get_slice(vals,2)
  CALL x%restore_slice(vals,2)
CASE(26)
  name='restore_local of blocks without synchronization'
  DO i=1,x%nblocks
    CALL y%get_local(vals,i)
    CALL x%restore_local(vals,i,wait=.TRUE.)
    DEALLOCATE(vals)
  END DO
CASE(27)
  name='stitch'
  CALL x%stitch(1)
CASE(28)
  name='borrow_local for reading'
  CALL x%borrow_local(bvals,OFT_ACCESS_READ)
  s=SUM(bvals)
  CALL x%release_local(bvals,OFT_ACCESS_READ,.FALSE.)
CASE(29)
  name='borrow_local for writing'
  CALL x%borrow_local(bvals,OFT_ACCESS_WRITE)
  bvals=c(1)
  CALL x%release_local(bvals,OFT_ACCESS_WRITE,.TRUE.)
CASE(30)
  name='borrow_local of a block for writing'
  CALL x%borrow_local(bvals,OFT_ACCESS_WRITE,2)
  bvals=c(1)
  CALL x%release_local(bvals,OFT_ACCESS_WRITE,.FALSE.,2)
CASE(31)
  name='borrow_local for reading and writing'
  CALL x%borrow_local(bvals,OFT_ACCESS_READWRITE)
  bvals=bvals*2.d0
  CALL x%release_local(bvals,OFT_ACCESS_READWRITE,.FALSE.)
CASE(32)
  name='borrow_local for accumulation'
  CALL x%borrow_local(bvals,OFT_ACCESS_ACCUMULATE)
  bvals=c(1)
  CALL x%release_local(bvals,OFT_ACCESS_ACCUMULATE,.TRUE.)
CASE(33)
  name='direct change of some values'
  SELECT TYPE(x)
  CLASS IS(VNAT)
    CALL x%sync_host()
    IF(x%n>0)x%v(1)=x%v(1)*2.d0
    CALL x%host_changed()
  END SELECT
CASE(34)
  name='set to random values'
  CALL x%set(c(1),random=.TRUE.)
CASE(35)
  name='set of a block to random values'
  CALL x%set(c(1),iblock=2,random=.TRUE.)
CASE(36)
  name='new vector and copy'
  CALL x%new(list(1)%f)
  CALL list(1)%f%copy(x)
  CALL x%set(c(1))
  CALL x%add(c(2),c(1),list(1)%f)
  CALL list(1)%f%delete
  DEALLOCATE(list(1)%f)
CASE(37)
  name='replacement by one scaled vector'
  s=0.d0
  CALL x%add(s,c(2),y)
CASE(38)
  name='replacement by two scaled vectors'
  s=0.d0
  CALL x%add(s,c(2),y,c(1),z)
CASE(39)
  name='maxpy of 19 vectors'
  CALL x%maxpy(c19,list19,19)
CASE(40)
  name='mdot of 19 vectors'
  s19=x%mdot(list19,19)
  s=SUM([(REAL(i,r8)*s19(i),i=1,19)])
END SELECT
IF(ASSOCIATED(vals))DEALLOCATE(vals)
END SUBROUTINE vec_op
! Does an operation compute vector values on the device? These can differ in rounding, as compilers combine
! multiplications and additions differently for the host and the device
FUNCTION rounded(iop) RESULT(dev)
INTEGER(i4), INTENT(in) :: iop
LOGICAL :: dev
dev=oft_env%use_gpu.AND.ANY(iop==[3,4,5,6,7,9,36,37,38,39])
END FUNCTION rounded
! All vector operations, for each state of the vector and its arguments
SUBROUTINE test_vectors(template)
CLASS(oft_vector), INTENT(in) :: template
INTEGER(i4) :: iop,ix,iy,smax
INTEGER(i8) :: nbytes
VT :: s,sref
CHARACTER(LEN=80) :: name
CHARACTER(LEN=20) :: states
CLASS(VCLS), POINTER :: x,y,z,xr,yr,zr
VT, POINTER, CONTIGUOUS :: v1(:),v2(:)
VT, POINTER :: r2(:)
NULLIFY(r2)
nbytes=oft_dev_stats%bytes_alloc-INT(template%stitch_info%dev_own%nbytes,i8) ! Seams keep their weights
smax=MERGE(3,0,oft_env%use_gpu)
DO iop=1,nvec_ops
  DO ix=0,smax
    DO iy=0,smax
      CALL template%new(x); CALL template%new(y); CALL template%new(z)
      CALL template%new(xr); CALL template%new(yr); CALL template%new(zr)
      CALL put(x,xr,1,ix); CALL put(y,yr,2,iy); CALL put(z,zr,3,iy)
      IF(ASSOCIATED(r2))DEALLOCATE(r2)
      CALL xr%get_local(r2)
      CALL vec_op(iop,x,y,z,s,name)
      CALL vec_op(iop,xr,yr,zr,sref,name)
      IF(iop==34.OR.iop==35)THEN ! Random values are different each time
        CALL x%borrow_local(v1,OFT_ACCESS_READ)
        CALL xr%borrow_local(v2,OFT_ACCESS_READWRITE)
        CALL check(is_number(REAL(SUM(v1),r8)),PREFIX//TRIM(name))
        ASSOCIATE(mp=>x%map(2))
          CALL check(.NOT.same(v1(mp%offset+1:mp%offset+mp%n),r2(mp%offset+1:mp%offset+mp%n)),PREFIX//TRIM(name)//' (old values)')
        END ASSOCIATE
        IF(iop==35)CALL check(same(v1(1:x%map(1)%n),v2(1:x%map(1)%n)),PREFIX//TRIM(name)//' (other blocks)')
        v2=v1
        CALL x%release_local(v1,OFT_ACCESS_READ,.FALSE.)
        CALL xr%release_local(v2,OFT_ACCESS_READWRITE,.FALSE.)
      END IF
      WRITE(states,'(A,2I2)')', states',ix,iy
      CALL check(close_to(REAL(s,r8),REAL(sref,r8)),PREFIX//TRIM(name)//TRIM(states)//' (result)')
#ifdef TEST_COMPLEX
      CALL check(close_to(AIMAG(s),AIMAG(sref)),PREFIX//TRIM(name)//TRIM(states)//' (result)')
#endif
      CALL compare(x,xr,PREFIX//TRIM(name)//TRIM(states)//' (vector)',rounding=rounded(iop))
      CALL compare(y,yr,PREFIX//TRIM(name)//TRIM(states)//' (argument)')
      CALL compare(z,zr,PREFIX//TRIM(name)//TRIM(states)//' (second argument)')
      CALL x%delete; CALL y%delete; CALL z%delete
      CALL xr%delete; CALL yr%delete; CALL zr%delete
      DEALLOCATE(x,y,z,xr,yr,zr)
    END DO
  END DO
END DO
DEALLOCATE(r2)
CALL check(oft_dev_stats%bytes_alloc==nbytes+INT(template%stitch_info%dev_own%nbytes,i8), &
  PREFIX//'device memory of deleted vectors')
END SUBROUTINE test_vectors
! Whole-vector operations for sizes at which device kernels divide the work differently, from empty vectors to the
! size of a 3D MUG example, with and without entries owned by others
SUBROUTINE test_vector_sizes
INTEGER(i4), PARAMETER :: sizes(13) = [0,1,2,3,17,255,257,1001,16383,16384,16385,50000,350001]
INTEGER(i4), PARAMETER :: ops(19) = [1,3,4,5,6,7,8,9,10,11,12,13,14,15,36,37,38,39,40]
INTEGER(i4) :: i,j,k,ic,iop,n,nshared,state(2)
VT :: s,sref
CHARACTER(LEN=80) :: name
CHARACTER(LEN=40) :: msg
TYPE(oft_seam), TARGET :: seam
TYPE(VPTR) :: v(6)
seam%full=.TRUE.
DO i=1,SIZE(sizes)
  n=sizes(i)
  DO nshared=0,MIN(n,1)*(n+2)/3,MAX(1,(n+2)/3)
    !---Every third entry is a copy of one owned by another process
    IF(nshared>0)THEN
      ALLOCATE(seam%lbe(nshared),seam%leo(nshared))
      seam%lbe=[(3*j-2,j=1,nshared)]
      seam%leo=.FALSE.
      IF(n>3)seam%leo(2)=.TRUE.
    END IF
    DO k=1,SIZE(ops)
      iop=ops(k)
      DO ic=1,MERGE(3,1,oft_env%use_gpu)
        SELECT CASE(ic) ! State of the vector and of its arguments (see `put`)
        CASE(1)
          state=0
        CASE(2)
          state=[1,3]
        CASE(3)
          state=[3,1]
        END SELECT
        IF((ic==1).AND.oft_env%use_gpu.AND.(n>1001))CYCLE ! Host only
        DO j=1,6
          ALLOCATE(VNAT::v(j)%f)
          SELECT TYPE(this=>v(j)%f)
          CLASS IS(VNAT)
            CALL setup_local(this,n,seam)
          END SELECT
        END DO
        CALL put(v(1)%f,v(4)%f,1,state(1)); CALL put(v(2)%f,v(5)%f,2,state(2)); CALL put(v(3)%f,v(6)%f,3,state(2))
        !---Shared entries only matter for sums, as they are not synchronized by these operations
        seam%nbe=nshared
        CALL vec_op(iop,v(1)%f,v(2)%f,v(3)%f,s,name)
        CALL vec_op(iop,v(4)%f,v(5)%f,v(6)%f,sref,name)
        seam%nbe=0
        WRITE(msg,'(A,I7,A,I6,A,I2)')', size',n,' (',nshared,') states',ic
        CALL check(is_number(ABS(s)).AND.(ABS(s-sref)<=1.d-12*MAX(ABS(sref),1.d0)),PREFIX//TRIM(name)//TRIM(msg)//' (result)')
        CALL compare(v(1)%f,v(4)%f,PREFIX//TRIM(name)//TRIM(msg)//' (vector)',rounding=rounded(iop))
        CALL compare(v(2)%f,v(5)%f,PREFIX//TRIM(name)//TRIM(msg)//' (argument)')
        DO j=1,6
          CALL v(j)%f%delete
          DEALLOCATE(v(j)%f)
        END DO
      END DO
    END DO
    CALL destory_seam(seam)
  END DO
END DO
CALL check(oft_dev_stats%bytes_alloc==0,PREFIX//'device memory of deleted vectors and weights')
END SUBROUTINE test_vector_sizes
! Setup a stand-alone vector
SUBROUTINE setup_local(vec,n,seam)
CLASS(VNAT), INTENT(inout) :: vec
INTEGER(i4), INTENT(in) :: n
TYPE(oft_seam), TARGET, INTENT(inout) :: seam
ALLOCATE(vec%v(n))
vec%n=n
vec%ng=n
vec%nslice=n
vec%stitch_info=>seam
END SUBROUTINE setup_local
! Values are only moved when they are needed
SUBROUTINE test_vector_transfers(template)
CLASS(oft_vector), INTENT(in) :: template
CLASS(VCLS), POINTER :: x,r
INTEGER(i4) :: i,iop
VT :: s
CHARACTER(LEN=80) :: name
CLASS(VCLS), POINTER :: y,z
VT, POINTER, CONTIGUOUS :: vd(:),vals(:)
CALL template%new(x); CALL template%new(r)
CALL put(x,r,1,0)
CALL oft_dev_reset_stats
SELECT TYPE(this=>x)
CLASS IS(VNAT)
  CALL this%borrow_device(vd,OFT_ACCESS_WRITE)
#ifdef OFT_GPU_OFFLOAD
  CALL check(ASSOCIATED(vd,this%v),PREFIX//'host address for map clauses')
#else
  CALL check(.NOT.ASSOCIATED(vd,this%v),PREFIX//'separate device memory')
#endif
  CALL k_scale(x%n,0.d0,vd)
  CALL this%release_device(vd,OFT_ACCESS_WRITE)
  CALL check(.NOT.ASSOCIATED(vd),PREFIX//'released pointer')
  CALL check_transfers(0,0,PREFIX//'write access on the device')
  CALL x%set(val(1.d0))
  CALL check_transfers(0,0,PREFIX//'set of values on the device')
  CALL this%borrow_device(vd,OFT_ACCESS_READ)
  CALL this%release_device(vd,OFT_ACCESS_READ)
  CALL check_transfers(0,0,PREFIX//'use on the device after set')
  CALL x%borrow_local(vals,OFT_ACCESS_READ)
  CALL check(same(vals,[(val(1.d0),i=1,x%n)]),PREFIX//'values set on the device')
  CALL x%release_local(vals,OFT_ACCESS_READ,.FALSE.)
  CALL check_transfers(0,1,PREFIX//'use on the host after set')
  CALL x%set(val(2.d0)) ! Changes both copies
  CALL x%borrow_local(vals,OFT_ACCESS_READ)
  CALL check(same(vals,[(val(2.d0),i=1,x%n)]),PREFIX//'values set on both sides')
  CALL x%release_local(vals,OFT_ACCESS_READ,.FALSE.)
  CALL this%borrow_device(vd,OFT_ACCESS_READ)
  CALL this%release_device(vd,OFT_ACCESS_READ)
  CALL check_transfers(0,0,PREFIX//'set of values on both sides')
  CALL x%borrow_local(vals,OFT_ACCESS_WRITE)
  vals=val(1.d0)
  CALL x%release_local(vals,OFT_ACCESS_WRITE,.FALSE.)
  CALL this%borrow_device(vd,OFT_ACCESS_READWRITE)
  CALL k_scale(x%n,2.d0,vd)
  CALL this%release_device(vd,OFT_ACCESS_READWRITE)
  CALL check_transfers(1,0,PREFIX//'repeated use on the device')
END SELECT
CALL x%borrow_local(vals,OFT_ACCESS_WRITE)
vals=val(3.d0)
CALL x%release_local(vals,OFT_ACCESS_WRITE,.FALSE.)
CALL check_transfers(0,0,PREFIX//'write access on the host')
CALL put(x,r,1,1)
CALL oft_dev_reset_stats
CALL x%copy(r)
CALL check_transfers(0,0,PREFIX//'copy to stale values')
CALL put(x,r,1,1)
CALL oft_dev_reset_stats
CALL x%stitch(0)
CALL check_transfers(0,MERGE(1,0,oft_stitch_active(x%stitch_info)),PREFIX//'stitch')
!---Operations run where fewer values have to be moved
CALL template%new(y); CALL template%new(z)
s=x%dot(x) ! Ownership weights are moved once
CALL put(x,r,1,1)
s=x%dot(x)
CALL oft_dev_reset_stats
DO iop=3,15
  !---All on the device
  CALL put(x,r,1,1); CALL put(y,r,2,1); CALL put(z,r,3,1)
  CALL oft_dev_reset_stats
  CALL vec_op(iop,x,y,z,s,name)
  CALL check_transfers(0,0,PREFIX//TRIM(name)//' of vectors on the device')
  !---All on the host, and only the device copy of the first vector stale
  DO i=0,3,3
    CALL put(x,r,1,i); CALL put(y,r,2,0); CALL put(z,r,3,0)
    CALL oft_dev_reset_stats
    CALL vec_op(iop,x,y,z,s,name)
    CALL check_transfers(0,0,PREFIX//TRIM(name)//' of vectors on the host')
  END DO
  !---One of two vectors on the device: the other is moved there once
  IF(ANY(iop==[4,6,7,10]))THEN
    CALL put(x,r,1,1); CALL put(y,r,2,0)
    CALL oft_dev_reset_stats
    CALL vec_op(iop,x,y,z,s,name)
    CALL vec_op(iop,x,y,z,s,name)
    CALL check_transfers(1,0,PREFIX//TRIM(name)//' of vectors on both sides')
  END IF
  !---One of three vectors on the device: it is moved to the host
  IF(ANY(iop==[5,9,11]))THEN
    CALL put(x,r,1,1); CALL put(y,r,2,0); CALL put(z,r,3,0)
    CALL oft_dev_reset_stats
    CALL vec_op(iop,x,y,z,s,name)
    CALL vec_op(iop,x,y,z,s,name)
    CALL check_transfers(0,1,PREFIX//TRIM(name)//' of vectors mostly on the host')
  END IF
END DO
!---Values that are replaced are not moved
CALL put(x,r,1,1); CALL put(y,r,2,0); CALL put(z,r,3,1)
CALL oft_dev_reset_stats
s=0.d0
CALL x%add(s,val(1.d0),y)
CALL check_transfers(0,0,PREFIX//'replacement by a vector on the host')
CALL y%add(s,val(1.d0),z)
CALL check_transfers(0,0,PREFIX//'replacement by a vector on the device')
!---Small vectors stay on the host
CALL put(x,r,1,1); CALL put(y,r,2,1)
i=oft_env%gpu_min_vec_size
oft_env%gpu_min_vec_size=x%n+1
CALL oft_dev_reset_stats
CALL x%add(val(1.d0),val(1.d0),y)
CALL check_transfers(0,2,PREFIX//'add of vectors below the size limit')
oft_env%gpu_min_vec_size=i
CALL x%delete; CALL r%delete; CALL y%delete; CALL z%delete
DEALLOCATE(x,r,y,z)
END SUBROUTINE test_vector_transfers
! GMRES with a matrix that uses the device: same solution as on the host, and no transfers of vectors between
! iterations
SUBROUTINE test_gmres(source,template)
CLASS(oft_native_matrix), INTENT(inout) :: source
CLASS(oft_vector), INTENT(inout) :: template
INTEGER(i4) :: i,k,ipre
INTEGER(i8) :: ntrans(2,2),nbytes
CHARACTER(LEN=40) :: msg
CLASS(VCLS), POINTER :: x,xr,g,g0
CLASS(MCLS), POINTER :: a
REAL(r8), POINTER, CONTIGUOUS :: vs(:)
VT, POINTER, CONTIGUOUS :: va(:)
TYPE(GMRES) :: solver
CALL template%new(x); CALL template%new(xr); CALL template%new(g); CALL template%new(g0)
CALL fill(g0,1)
CALL native_matrix_share(source,a)
CALL source%borrow_vals(vs,OFT_ACCESS_READ)
SELECT TYPE(a)
CLASS IS(MNAT)
  CALL a%borrow_vals(va,OFT_ACCESS_WRITE)
  DO i=1,source%nr ! Remove the null space of the Laplacian
    DO k=source%kr(i),source%kr(i+1)-1
#ifdef TEST_COMPLEX
      va(k)=CMPLX(vs(k),0.1d0*vs(k),c8)
#else
      va(k)=vs(k)
#endif
      IF(source%lc(k)==i)va(k)=1.01d0*va(k)
    END DO
  END DO
  CALL a%release_vals(va,OFT_ACCESS_WRITE)
END SELECT
CALL source%release_vals(vs,OFT_ACCESS_READ)
CALL a%assemble(x)
solver%A=>a
solver%nrits=10
DO ipre=0,NPRE
  WRITE(msg,'(A,I2)')'GMRES, preconditioner',ipre
  !---Reference
  CALL set_offload(.FALSE.)
  CALL set_pre
  solver%its=4000; solver%atol=0.d0; solver%rtol=1.d-12
  nbytes=oft_dev_stats%bytes_alloc
  CALL oft_dev_reset_stats
  CALL xr%set(val(0.d0)); CALL g%copy(g0)
  CALL solver%apply(xr,g)
  CALL check(solver%cits>0,PREFIX//TRIM(msg)//' on the host')
  CALL check(oft_dev_stats%bytes_alloc==nbytes,PREFIX//TRIM(msg)//' without use of the device')
  CALL check_transfers(0,0,PREFIX//TRIM(msg)//' without transfers')
  CALL solver%delete
  IF(oft_env%use_gpu)THEN
    CALL set_offload(.TRUE.)
    CALL set_pre
    CALL x%set(val(0.d0)); CALL g%copy(g0)
    CALL solver%apply(x,g)
    CALL check(solver%cits>0,PREFIX//TRIM(msg)//' on the device')
    CALL near_check(x,xr,1.d-9,PREFIX//TRIM(msg)//' solution')
    CALL solver%delete
    IF(oft_env%nprocs==1)THEN
      !---Same transfers for 8 and 35 iterations, which include restarts
      solver%rtol=0.d0
      DO i=1,2
        CALL set_pre
        solver%its=MERGE(8,35,i==1)
        CALL x%set(val(0.d0)); CALL g%copy(g0)
        CALL oft_dev_reset_stats
        CALL solver%apply(x,g)
        ntrans(:,i)=[oft_dev_stats%nupload,oft_dev_stats%ndownload]
        CALL solver%delete
      END DO
      CALL check(ALL(ntrans(:,1)==ntrans(:,2)),PREFIX//TRIM(msg)//' without transfers between iterations')
      CALL check((ntrans(1,2)<=8).AND.(ntrans(2,2)<=1),PREFIX//TRIM(msg)//' with few transfers')
      IF(ANY(ntrans(:,1)/=ntrans(:,2)).OR.(ntrans(1,2)>8))WRITE(*,*)'Transfers: ',ntrans
    END IF
  END IF
END DO
CALL a%delete
CALL x%delete; CALL xr%delete; CALL g%delete; CALL g0%delete
DEALLOCATE(a,x,xr,g,g0)
CONTAINS
! Use device for products?
SUBROUTINE set_offload(offload)
LOGICAL, INTENT(in) :: offload
SELECT TYPE(a)
CLASS IS(MNAT)
  a%offload=offload
END SELECT
END SUBROUTINE set_offload
! Attach a new preconditioner: none (0), diagonal (1) or identity (2)
SUBROUTINE set_pre
NULLIFY(solver%pre)
solver%A=>a
SELECT CASE(ipre)
CASE(1)
  ALLOCATE(DIAGPRE::solver%pre)
  solver%pre%A=>a
#ifndef TEST_COMPLEX
CASE(2)
  ALLOCATE(oft_identity_inv::solver%pre)
  solver%pre%A=>a
#endif
END SELECT
END SUBROUTINE set_pre
END SUBROUTINE test_gmres
! Compare host values of two vectors with a tolerance relative to the largest value
SUBROUTINE near_check(x,r,tol,msg)
CLASS(VCLS), INTENT(inout) :: x,r
REAL(r8), INTENT(in) :: tol
CHARACTER(LEN=*), INTENT(in) :: msg
VT, POINTER, CONTIGUOUS :: v1(:),v2(:)
CALL x%borrow_local(v1,OFT_ACCESS_READ)
CALL r%borrow_local(v2,OFT_ACCESS_READ)
CALL check(is_number(MAXVAL(ABS(v1-v2))).AND.(MAXVAL(ABS(v1-v2))<=tol*MAXVAL(ABS(v2))),msg)
CALL x%release_local(v1,OFT_ACCESS_READ,.FALSE.)
CALL r%release_local(v2,OFT_ACCESS_READ,.FALSE.)
END SUBROUTINE near_check
! Give matrix values to `a` and its reference, and leave the copies of `a` in one of 4 states (see `put`)
SUBROUTINE put_mat(a,r,state)
CLASS(MCLS), POINTER, INTENT(inout) :: a,r
INTEGER(i4), INTENT(in) :: state
INTEGER(i4) :: i
VT, POINTER, CONTIGUOUS :: vals(:),rvals(:),vd(:)
SELECT TYPE(r)
CLASS IS(MNAT)
  CALL r%borrow_vals(rvals,OFT_ACCESS_WRITE)
  DO i=1,r%nnz
    rvals(i)=val(1.d0+COS(0.21d0*i))
  END DO
  SELECT TYPE(a)
  CLASS IS(MNAT)
    CALL a%borrow_vals(vals,OFT_ACCESS_WRITE)
    vals=rvals*MERGE(0.5d0,1.d0,state==1)
    IF(state==3)vals=0.d0
    CALL a%release_vals(vals,OFT_ACCESS_WRITE)
    IF(state==1)THEN
      CALL a%borrow_device(vd,OFT_ACCESS_READWRITE)
      CALL k_scale(a%nnz,2.d0,vd)
      CALL a%release_device(vd,OFT_ACCESS_READWRITE)
    ELSE IF(state>1)THEN
      CALL a%borrow_device(vd,OFT_ACCESS_READ)
      CALL a%release_device(vd,OFT_ACCESS_READ)
    END IF
    IF(state==3)THEN
      CALL a%borrow_vals(vals,OFT_ACCESS_WRITE)
      vals=rvals
      CALL a%release_vals(vals,OFT_ACCESS_WRITE)
    END IF
  END SELECT
  CALL r%release_vals(rvals,OFT_ACCESS_WRITE)
END SELECT
END SUBROUTINE put_mat
! Compare the device values, then the host values, of a matrix with its reference
SUBROUTINE compare_mat(a,r,msg)
CLASS(MCLS), POINTER, INTENT(inout) :: a,r
CHARACTER(LEN=*), INTENT(in) :: msg
VT, POINTER, CONTIGUOUS :: vals(:),rvals(:),vd(:)
SELECT TYPE(r)
CLASS IS(MNAT)
  CALL r%borrow_vals(rvals,OFT_ACCESS_READ)
  SELECT TYPE(a)
  CLASS IS(MNAT)
    IF(oft_env%use_gpu)THEN
      ALLOCATE(vals(a%nnz))
      CALL a%borrow_device(vd,OFT_ACCESS_READ)
      CALL k_copy(a%nnz,vd,vals)
      CALL a%release_device(vd,OFT_ACCESS_READ)
      CALL check(same(vals,rvals),msg//' (device values)')
      DEALLOCATE(vals)
    END IF
    CALL a%borrow_vals(vals,OFT_ACCESS_READ)
    CALL check(same(vals,rvals),msg//' (host values)')
    CALL a%release_vals(vals,OFT_ACCESS_READ)
  END SELECT
  CALL r%release_vals(rvals,OFT_ACCESS_READ)
END SELECT
END SUBROUTINE compare_mat
! Apply one operation to matrix `a`, with source `x` and result `y`
SUBROUTINE mat_op(iop,a,x,y,name)
INTEGER(i4), INTENT(in) :: iop
CLASS(MCLS), POINTER, INTENT(inout) :: a
CLASS(VCLS), POINTER, INTENT(inout) :: x,y
CHARACTER(LEN=*), INTENT(out) :: name
INTEGER(i4) :: i,j
VT :: b(1,1)
VT, POINTER, CONTIGUOUS :: vals(:)
SELECT TYPE(a)
CLASS IS(MNAT)
SELECT CASE(iop)
CASE(1)
  name='apply'
  CALL a%apply(x,y)
CASE(2)
  name='transposed apply'
  CALL a%applyt(x,y)
CASE(3)
  name='set_values'
  DO i=1,a%nr
    b=val(REAL(i,r8))
    CALL a%set_values([i],a%lc(a%kr(i):a%kr(i)),b,1,1)
  END DO
CASE(4)
  name='add_values'
  DO i=1,a%nr
    b=val(REAL(i,r8))
    CALL a%add_values([i],a%lc(a%kr(i):a%kr(i)),b,1,1)
  END DO
CASE(5)
  name='atomic_add_values from several threads'
  !$omp parallel do private(b,j) schedule(static,1)
  DO i=1,a%nr
    DO j=a%kr(i),a%kr(i+1)-1
      b=val(REAL(i,r8))
      CALL a%atomic_add_values([i],a%lc(j:j),b,1,1)
    END DO
  END DO
CASE(6)
  name='zero'
  CALL a%zero()
CASE(7)
  name='zero_rows'
  CALL a%zero_rows(2,[1,3])
CASE(8)
  name='zero_cols'
  CALL a%zero_cols(2,[1,3])
CASE(9)
  name='assemble with diagonal'
  CALL a%assemble(y)
CASE(10)
  name='borrow_vals for reading and writing'
  CALL a%borrow_vals(vals,OFT_ACCESS_READWRITE)
  vals=2.d0*vals
  CALL a%release_vals(vals,OFT_ACCESS_READWRITE)
CASE(11)
  name='direct change of some values'
  CALL a%sync_host()
  IF(a%nnz>0)a%M(1)=2.d0*a%M(1)
  CALL a%host_changed()
CASE(12)
  name='borrow_vals for writing'
  CALL a%borrow_vals(vals,OFT_ACCESS_WRITE)
  vals=val(4.d0)
  CALL a%release_vals(vals,OFT_ACCESS_WRITE)
CASE(13)
  name='assemble'
  CALL a%assemble()
CASE(14)
  name='apply after assembly'
  CALL a%apply(x,y)
CASE(15)
  name='offloaded apply'
  CALL a%apply(x,y)
CASE(16)
  name='offloaded apply with OpenMP kernel'
  native_dev_use_lib=.FALSE.
  CALL a%apply(x,y)
  native_dev_use_lib=.TRUE.
CASE(17)
  name='offloaded apply before and after a change of values'
  CALL a%apply(x,y)
  CALL a%borrow_vals(vals,OFT_ACCESS_READWRITE)
  vals=-3.d0*vals
  CALL a%release_vals(vals,OFT_ACCESS_READWRITE)
  CALL a%apply(x,y)
END SELECT
END SELECT
END SUBROUTINE mat_op
! All CRS matrix operations, for each state of the matrix and vectors
SUBROUTINE test_matrices(template,source)
CLASS(oft_vector), INTENT(in) :: template
CLASS(oft_native_matrix), INTENT(inout) :: source
INTEGER(i4) :: iop,im,iv,smax,nops,nup
INTEGER(i4), POINTER, CONTIGUOUS :: kr(:),lc(:)
INTEGER(i8) :: nbytes
CHARACTER(LEN=80) :: name
CHARACTER(LEN=20) :: states
CLASS(MCLS), POINTER :: a,r
CLASS(VCLS), POINTER :: x,y,xr,yr
smax=MERGE(3,0,oft_env%use_gpu)
nops=nmat_ops
IF(oft_env%use_gpu)THEN
  nops=nmat_ops+nmat_dev
  CALL native_pattern_borrow_device(source%pattern,kr,lc) ! Stays on the device
END IF
nbytes=oft_dev_stats%bytes_alloc
DO iop=1,nops
  DO im=0,smax
    DO iv=0,smax
      CALL native_matrix_share(source,a); CALL native_matrix_share(source,r)
      CALL template%new(x); CALL template%new(xr)
      CALL template%new(y); CALL template%new(yr)
      CALL put(x,xr,1,iv); CALL put(y,yr,2,iv)
      CALL put_mat(a,r,im)
      IF(oft_env%use_gpu)CALL oft_dev_reset_stats
      SELECT TYPE(a)
      CLASS IS(MNAT)
        a%offload=(iop>nmat_ops)
      END SELECT
      CALL mat_op(iop,a,x,y,name)
      !---Assembly from several threads moves the values once
      IF((iop==5).AND.(im>0))CALL check_transfers(0,MERGE(1,0,im==1),PREFIX//TRIM(name)//' (transfers)')
      !---Old values of the result are not needed
      IF((iop<=2).AND.(im/=1).AND.(oft_env%nprocs==1))CALL check_transfers(0,MERGE(1,0,iv==1), &
        PREFIX//TRIM(name)//' (transfers)')
      !---Values are moved to the device once
      IF((iop==15.OR.iop==16).AND.(oft_env%nprocs==1))THEN
        nup=MERGE(1,0,im==0.OR.im==3)+MERGE(1,0,iv==0.OR.iv==3)
        CALL check_transfers(nup,0,PREFIX//TRIM(name)//' (transfers)')
        CALL mat_op(iop,a,x,y,name)
        CALL check_transfers(0,0,PREFIX//TRIM(name)//' (repeated transfers)')
      END IF
      CALL mat_op(iop,r,xr,yr,name)
      WRITE(states,'(A,2I2)')', states',im,iv
      CALL compare_mat(a,r,PREFIX//TRIM(name)//TRIM(states)//' (matrix)')
      CALL compare(y,yr,PREFIX//TRIM(name)//TRIM(states)//' (vector)',rounding=(iop>nmat_ops))
      CALL a%delete; CALL r%delete
      CALL x%delete; CALL xr%delete; CALL y%delete; CALL yr%delete
      DEALLOCATE(a,r,x,xr,y,yr)
    END DO
  END DO
END DO
CALL check(oft_dev_stats%bytes_alloc==nbytes,PREFIX//'device memory of deleted matrices')
END SUBROUTINE test_matrices
! Values of a dense matrix, see `put_mat`
SUBROUTINE put_dense(a,r,state,source)
TYPE(DNAT), TARGET, INTENT(inout) :: a,r
INTEGER(i4), INTENT(in) :: state
VT, OPTIONAL, INTENT(in) :: source(:,:) ! Values to use
INTEGER(i4) :: i,j
VT, POINTER, CONTIGUOUS :: vals(:,:),rvals(:,:),vd(:,:)
CALL r%borrow_vals(rvals,OFT_ACCESS_WRITE)
DO j=1,r%nc
  DO i=1,r%nr
    rvals(i,j)=val(1.d0+COS(0.21d0*i+0.13d0*j))
  END DO
END DO
IF(PRESENT(source))rvals=source
CALL a%borrow_vals(vals,OFT_ACCESS_WRITE)
vals=rvals*MERGE(0.5d0,1.d0,state==1)
IF(state==3)vals=0.d0
CALL a%release_vals(vals,OFT_ACCESS_WRITE)
IF(state==1)THEN
  CALL a%borrow_device(vd,OFT_ACCESS_READWRITE)
  CALL k_scale(SIZE(vd),2.d0,vd)
  CALL a%release_device(vd,OFT_ACCESS_READWRITE)
ELSE IF(state>1)THEN
  CALL a%borrow_device(vd,OFT_ACCESS_READ)
  CALL a%release_device(vd,OFT_ACCESS_READ)
END IF
IF(state==3)THEN
  CALL a%borrow_vals(vals,OFT_ACCESS_WRITE)
  vals=rvals
  CALL a%release_vals(vals,OFT_ACCESS_WRITE)
END IF
CALL r%release_vals(rvals,OFT_ACCESS_WRITE)
END SUBROUTINE put_dense
! Compare dense matrix values, see `compare_mat`
SUBROUTINE compare_dense(a,r,msg)
TYPE(DNAT), TARGET, INTENT(inout) :: a,r
CHARACTER(LEN=*), INTENT(in) :: msg
VT, POINTER, CONTIGUOUS :: vals(:,:),rvals(:,:),vd(:,:)
CALL r%borrow_vals(rvals,OFT_ACCESS_READ)
IF(oft_env%use_gpu)THEN
  ALLOCATE(vals(a%nr,a%nc))
  CALL a%borrow_device(vd,OFT_ACCESS_READ)
  CALL check(ALL(SHAPE(vd)==[a%nr,a%nc]),msg//' (shape of device values)')
  CALL k_copy(SIZE(vd),vd,vals)
  CALL a%release_device(vd,OFT_ACCESS_READ)
  CALL check(same(RESHAPE(vals,[SIZE(vals)]),RESHAPE(rvals,[SIZE(rvals)])),msg//' (device values)')
  DEALLOCATE(vals)
END IF
CALL a%borrow_vals(vals,OFT_ACCESS_READ)
CALL check(same(RESHAPE(vals,[SIZE(vals)]),RESHAPE(rvals,[SIZE(rvals)])),msg//' (host values)')
CALL a%release_vals(vals,OFT_ACCESS_READ)
CALL r%release_vals(rvals,OFT_ACCESS_READ)
END SUBROUTINE compare_dense
! Apply one operation to dense matrix `a`, with sources `x` (column space), `u` (row space)
SUBROUTINE dense_op(iop,ref,a,x,u,y,w,name)
INTEGER(i4), INTENT(in) :: iop
LOGICAL, INTENT(in) :: ref ! Is `a` the reference?
TYPE(DNAT), TARGET, INTENT(inout) :: a
CLASS(VCLS), POINTER, INTENT(inout) :: x,u,y,w
CHARACTER(LEN=*), INTENT(out) :: name
INTEGER(i4) :: i
VT :: b(1,1)
VT, POINTER, CONTIGUOUS :: vals(:,:)
a%offload=(iop>ndense_ops).AND.(.NOT.ref)
SELECT CASE(iop)
CASE(1)
  name='dense apply'
  CALL a%apply(x,y)
CASE(2)
  name='dense transposed apply'
  CALL a%applyt(u,w)
CASE(3)
  name='dense set_values'
  b=val(5.d0)
  CALL a%set_values([2],[1],b,1,1)
CASE(4)
  name='dense add_values'
  b=val(5.d0)
  CALL a%add_values([2],[1],b,1,1)
CASE(5)
  name='dense atomic_add_values from several threads'
  !$omp parallel do private(b) schedule(static,1)
  DO i=1,a%nr
    b=val(REAL(i,r8))
    CALL a%atomic_add_values([i],[1],b,1,1)
  END DO
CASE(6)
  name='dense zero'
  CALL a%zero()
CASE(7)
  name='dense zero_rows'
  CALL a%zero_rows(2,[1,3])
CASE(8)
  name='dense assemble with diagonal'
  CALL a%assemble(y)
CASE(9)
  name='dense assemble'
  CALL a%assemble()
CASE(10)
  name='dense borrow_vals for reading and writing'
  CALL a%borrow_vals(vals,OFT_ACCESS_READWRITE)
  vals=2.d0*vals
  CALL a%release_vals(vals,OFT_ACCESS_READWRITE)
CASE(11)
  name='dense borrow_vals for writing'
  CALL a%borrow_vals(vals,OFT_ACCESS_WRITE)
  vals=val(4.d0)
  CALL a%release_vals(vals,OFT_ACCESS_WRITE)
CASE(12)
  name='dense direct change of some values'
  CALL a%sync_host()
  a%M(1,1)=2.d0*a%M(1,1)
  CALL a%host_changed()
CASE(13)
  name='dense set of a zero-size block'
  CALL a%set_values([INTEGER(i4) ::],[INTEGER(i4) ::],b(1:0,1:0),0,0)
CASE(14)
  name='dense products with several vectors'
  CALL dense_multi(ref,a,x,u,y,w)
CASE(15)
  name='offloaded dense products'
  CALL a%apply(x,y)
  CALL a%applyt(u,w)
CASE(16)
  name='offloaded dense products with several vectors'
  CALL dense_multi(ref,a,x,u,y,w)
CASE(17)
  name='offloaded dense product after a change of values'
  CALL a%apply(x,y)
  CALL a%borrow_vals(vals,OFT_ACCESS_READWRITE)
  vals=-3.d0*vals
  CALL a%release_vals(vals,OFT_ACCESS_READWRITE)
  CALL a%apply(x,y)
END SELECT
END SUBROUTINE dense_op
! Products of a dense matrix and its transpose with 3 vectors at once, or one by one for the reference
SUBROUTINE dense_multi(ref,a,x,u,y,w)
LOGICAL, INTENT(in) :: ref
TYPE(DNAT), TARGET, INTENT(inout) :: a
CLASS(VCLS), POINTER, INTENT(inout) :: x,u,y,w
INTEGER(i4) :: i
VT, ALLOCATABLE :: xs(:,:),us(:,:),ys(:,:),ws(:,:)
VT, POINTER :: vals(:)
NULLIFY(vals)
ALLOCATE(xs(a%nc,3),us(a%nr,3),ys(a%nr,3),ws(a%nc,3))
CALL x%get_local(vals)
DO i=1,3
  xs(:,i)=vals*(0.5d0*i)
END DO
DEALLOCATE(vals)
CALL u%get_local(vals)
DO i=1,3
  us(:,i)=vals-1.d0*i
END DO
DEALLOCATE(vals)
IF(ref)THEN
  DO i=1,3
    CALL x%restore_local(xs(:,i))
    CALL u%restore_local(us(:,i))
    CALL a%apply(x,y)
    CALL a%applyt(u,w)
    CALL y%get_local(vals)
    ys(:,i)=vals
    DEALLOCATE(vals)
    CALL w%get_local(vals)
    ws(:,i)=vals
    DEALLOCATE(vals)
  END DO
ELSE
  CALL a%apply_multi(3,xs,ys)
  CALL a%apply_multi(3,us,ws,trans=.TRUE.)
END IF
CALL y%restore_local(ys(:,1)-2.d0*ys(:,2)+3.d0*ys(:,3))
CALL w%restore_local(ws(:,1)-2.d0*ws(:,2)+3.d0*ws(:,3))
DEALLOCATE(xs,us,ys,ws)
END SUBROUTINE dense_multi
! All dense matrix operations, for each state of the matrix and vectors
SUBROUTINE test_dense()
INTEGER(i4), PARAMETER :: nc=30
INTEGER(i4) :: iop,im,iv,k,smax,nr,isize
CHARACTER(LEN=80) :: name
CHARACTER(LEN=20) :: states
TYPE(DNAT), TARGET :: a,r
TYPE(oft_seam), TARGET :: seam
TYPE(oft_native_vector) :: rowvec,colvec
TYPE(VPTR) :: v(8)
smax=MERGE(3,0,oft_env%use_gpu)
!---Vectors on this process only
seam%full=.TRUE.
DO isize=1,2 ! Also without any rows
nr=MERGE(20,0,isize==1)
CALL native_vector_setup_local(rowvec,nr,seam)
CALL native_vector_setup_local(colvec,nc,seam)
DO iop=1,ndense_ops+MERGE(ndense_dev,0,oft_env%use_gpu)
  IF((isize==2).AND.(iop>2).AND.(iop<=ndense_ops))CYCLE ! Only products, others use some of the rows
  DO im=0,smax
    DO iv=0,smax
      a%nr=nr; a%nc=nc; r%nr=nr; r%nc=nc
      ALLOCATE(a%M(nr,nc),r%M(nr,nc))
      DO k=1,8 ! x, u, y, w and their references
        IF(MOD((k-1)/2,2)==0.EQV.(k<=4))THEN
          CALL colvec%new(v(k)%f)
        ELSE
          CALL rowvec%new(v(k)%f)
        END IF
      END DO
      DO k=1,7,2
        CALL put(v(k)%f,v(k+1)%f,k,iv)
      END DO
      CALL put_dense(a,r,im)
      CALL dense_op(iop,.FALSE.,a,v(1)%f,v(3)%f,v(5)%f,v(7)%f,name)
      CALL dense_op(iop,.TRUE.,r,v(2)%f,v(4)%f,v(6)%f,v(8)%f,name)
      WRITE(states,'(A,2I2)')', states',im,iv
      CALL compare_dense(a,r,PREFIX//TRIM(name)//TRIM(states)//' (matrix)')
      CALL compare(v(5)%f,v(6)%f,PREFIX//TRIM(name)//TRIM(states)//' (vector)',rounding=(iop>=ndense_ops))
      CALL compare(v(7)%f,v(8)%f,PREFIX//TRIM(name)//TRIM(states)//' (vector)',rounding=(iop>=ndense_ops))
      DO k=1,8
        CALL v(k)%f%delete
        DEALLOCATE(v(k)%f)
      END DO
      CALL a%delete; CALL r%delete
    END DO
  END DO
END DO
CALL rowvec%delete; CALL colvec%delete
END DO
CALL check(oft_dev_stats%bytes_alloc==0,PREFIX//'device memory of deleted dense matrices')
END SUBROUTINE test_dense
! Inverse (real) or LU solution (complex) of a dense matrix, on the host and on the device, for each state of its
! copies. Then remove the device copy, which must keep the current values
SUBROUTINE test_dense_factor()
INTEGER(i4), PARAMETER :: n=30,nrhs=2
INTEGER(i4) :: i,j,im,idev,ierr,nmove(2)
CHARACTER(LEN=60) :: msg
VT :: s(n,n),x(n,nrhs),b(n,nrhs)
VT, POINTER, CONTIGUOUS :: vals(:,:),vv(:),vw(:)
TYPE(DNAT), TARGET :: a,r
TYPE(oft_seam), TARGET :: seam
TYPE(oft_native_vector) :: vec
CLASS(VCLS), POINTER :: v,vr,w,wr
DO j=1,n
  DO i=1,n
#ifdef TEST_COMPLEX
    s(i,j)=CMPLX(SIN(1.3d0*i+0.7d0*j*j),COS(0.3d0*i*j),c8)
    IF(MOD(i,n)+1==j)s(i,j)=s(i,j)+3.d0 ! Needs row exchanges
#else
    s(i,j)=EXP(-0.05d0*ABS(i-j))
#endif
  END DO
END DO
a%nr=n; a%nc=n; r%nr=n; r%nc=n
ALLOCATE(a%M(n,n),r%M(n,n))
seam%full=.TRUE.
CALL native_vector_setup_local(vec,n,seam)
CALL vec%new(v); CALL vec%new(vr); CALL vec%new(w); CALL vec%new(wr)
CALL put(v,vr,1,0)
DO idev=0,MERGE(2,0,oft_env%use_gpu) ! On the host, on the device, and on the host as the matrix is too small
  a%offload=(idev>0)
  oft_env%gpu_min_size=MERGE(n+1,0,idev==2)
  DO im=0,MERGE(3,0,oft_env%use_gpu)
    WRITE(msg,'(2A,2I2)')PREFIX,'dense factorization',idev,im
    CALL put_dense(a,r,im,s)
    CALL oft_dev_reset_stats
#ifdef TEST_COMPLEX
    DO j=1,nrhs
      b(:,j)=[(val(COS(1.d0*i*j)),i=1,n)]
    END DO
    x=b
    CALL native_dense_lu_solve(a,nrhs,x,ierr)
    CALL check(ierr==0,TRIM(msg)//' (error)')
#else
    CALL native_dense_cholesky_inv(a,ierr)
    CALL check(ierr==0,TRIM(msg)//' (error)')
#endif
    !---Only stale values are moved, to the side where the work is done
    nmove=0
    IF((idev==1).AND.((im==0).OR.(im==3)))nmove(1)=1
    IF((idev/=1).AND.(im==1))nmove(2)=1
    CALL check_transfers(nmove(1),nmove(2),TRIM(msg))
#ifdef TEST_COMPLEX
    CALL check(MAXVAL(ABS(MATMUL(s,x)-b))<=1.d-11*MAXVAL(ABS(b)),TRIM(msg)//' (solution)')
    CALL a%delete_device
#else
    !---Product with the inverse, where it was computed
    CALL a%apply(v,w)
    CALL r%apply(w,wr)
    DO i=1,3 ! With and without a device copy
      CALL a%borrow_vals(vals,OFT_ACCESS_READ)
      x=MATMUL(MATMUL(s,vals),s(:,1:nrhs))-s(:,1:nrhs)
      CALL check(MAXVAL(ABS(x))<=1.d-11,TRIM(msg)//' (inverse)')
      CALL a%release_vals(vals,OFT_ACCESS_READ)
      IF(i==2)CALL a%delete_device
    END DO
    CALL v%borrow_local(vv,OFT_ACCESS_READ)
    CALL wr%borrow_local(vw,OFT_ACCESS_READ)
    CALL check(MAXVAL(ABS(vw-vv))<=1.d-11*MAXVAL(ABS(vv)),TRIM(msg)//' (product)')
    CALL v%release_local(vv,OFT_ACCESS_READ,.FALSE.)
    CALL wr%release_local(vw,OFT_ACCESS_READ,.FALSE.)
#endif
    CALL check(ASSOCIATED(a%M),TRIM(msg)//' (matrix kept)')
    CALL a%delete_device ! Without a device copy
  END DO
END DO
!---Matrices that cannot be factored
DO idev=0,MERGE(1,0,oft_env%use_gpu)
  a%offload=(idev==1)
#ifdef TEST_COMPLEX
  s=(0.d0,0.d0)
  CALL put_dense(a,r,0,s)
  CALL native_dense_lu_solve(a,nrhs,x,ierr)
#else
  CALL put_dense(a,r,0,-s)
  CALL native_dense_cholesky_inv(a,ierr)
#endif
  CALL check(ierr/=0,PREFIX//'dense factorization of singular or indefinite matrix')
  CALL a%delete_device
END DO
CALL v%delete; CALL vr%delete; CALL w%delete; CALL wr%delete; CALL vec%delete
DEALLOCATE(v,vr,w,wr)
CALL a%delete; CALL r%delete
CALL check(oft_dev_stats%bytes_alloc==0,PREFIX//'device memory of factored dense matrices')
END SUBROUTINE test_dense_factor
