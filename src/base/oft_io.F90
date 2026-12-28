!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
!> @file oft_io.F90
!
!> HDF5 file manipulation for output and restart data.
!!
!! Functions to write and read HDF5 data files and XDMF files for visit
!! - Parallel restart file creation and read in
!! - Data output for plotting
!! - XDMF reference files for plot files
!!
!! @author Chris Hansen
!! @date Summer 2010
!! @ingroup doxy_oft_base
!------------------------------------------------------------------------------
MODULE oft_io
USE oft_base
USE hdf5
IMPLICIT NONE
#include "local.h"
!------------------------------------------------------------------------------
!> Binary output file object
!------------------------------------------------------------------------------
TYPE :: oft_bin_file
  LOGICAL :: header_written = .FALSE. !< Was header written during this run
  INTEGER(i4) :: io_unit = 0 !< Output unit for file
  INTEGER(i4) :: ncomm = 0 !< Number of comment lines
  INTEGER(i4) :: nfields = 0 !< Number of fields
  INTEGER(i4) :: nbytes = 0 !< Number of bytes per line
  INTEGER(i4), POINTER, DIMENSION(:) :: field_size => NULL() !< Dimension of each field
  CHARACTER(LEN=OFT_PATH_SLEN) :: filename = '' !< Output filename
  CHARACTER(LEN=OFT_SLEN) :: filedesc = '' !< Description string
  CHARACTER(LEN=2), POINTER, DIMENSION(:) :: field_type => NULL() !< Field types
  CHARACTER(LEN=OFT_SLEN), POINTER, DIMENSION(:) :: field_names => NULL() !< Field names
  CHARACTER(LEN=OFT_SLEN), POINTER, DIMENSION(:) :: field_desc => NULL() !< Field descriptions
  CHARACTER(LEN=OFT_SLEN), POINTER, DIMENSION(:) :: comm_lines => NULL() !< Comment lines
CONTAINS
  !> Create object and allocate storage
  PROCEDURE :: setup => bin_file_setup
  !> Open output file for writing
  PROCEDURE :: open => bin_file_open
  !> Close output file
  PROCEDURE :: close => bin_file_close
  !> Add field to output file
  PROCEDURE :: add_field => bin_file_add
  !> Add comment line to output file
  PROCEDURE :: add_comm => bin_file_add_comm
  !> Write header containing metadata to file
  PROCEDURE :: write_header => bin_file_header
  !>
  PROCEDURE :: write => bin_file_write
  !>
  PROCEDURE :: flush => bin_file_flush
END TYPE oft_bin_file
!------------------------------------------------------------------------------
!> HDF5 restart structure
!!
!! Contains definition and data for saving/loading to distributed restart
!! files.
!!
!! @note Local ownership in HDF5 files is different from linear algebra
!! ownership.
!------------------------------------------------------------------------------
TYPE :: hdf5_rst
  LOGICAL :: full = .TRUE. !< Distributed data flag
  INTEGER(i4) :: count = 0 !< Number of values owned by local process
  INTEGER(i8) :: offset = 0 !< Offset in global array
  INTEGER(i8) :: dim = 0 !< Length of global array
  REAL(r8), POINTER, DIMENSION(:) :: data => NULL() !< Array holding local data
END TYPE hdf5_rst
!------------------------------------------------------------------------------
!> Handle to an open HDF5 file
!!
!! Opened with \ref oft_io::hdf5_open_file and closed with \ref oft_io::hdf5_close_file.
!! Passing a handle (`handle=` argument) to \ref oft_io::hdf5_write, \ref oft_io::hdf5_read,
!! \ref oft_io::hdf5_field_exist and related routines performs the operation on the already
!! open file, instead of opening and closing the file for every call. This reduces the number
!! of file-system metadata operations, which can be slow on large parallel file systems.
!!
!! Handles are either local (default) or global:
!! - A local handle (`local=.TRUE.`) is used only by the rank that opened it, like the
!!   routines called without a handle.
!! - A global handle (`local=.FALSE.`) is shared by all ranks in `oft_env%comm`: every rank must
!!   open the handle, make the same sequence of calls using it, and close it. Non-distributed
!!   data is written by rank 0 only, and read by rank 0 and broadcast to all other ranks.
!!
!! A global handle is opened on all ranks with HDF5's MPI-IO driver (`mpio`) when built with
!! parallel HDF5 (and more than one rank is used). In this case HDF5 calls that create, open,
!! delete or close objects are made on all ranks, while raw data for non-distributed datasets
!! is only written or read on rank 0. Otherwise the file is only ever opened on rank 0 and
!! distributed data is sent to (or from) rank 0 over MPI, so other ranks never access the
!! file (and never need to see a file just created on another node).
!------------------------------------------------------------------------------
TYPE :: hdf5_file
  INTEGER(HID_T) :: id = -1 !< HDF5 file identifier (only valid if `has_id`)
  LOGICAL :: is_open = .FALSE. !< Is the handle open?
  LOGICAL :: local = .TRUE. !< Handle used by this rank only? (otherwise shared by all ranks)
  LOGICAL :: mpio = .FALSE. !< File opened on all ranks with the MPI-IO driver?
  LOGICAL :: has_id = .FALSE. !< Is the file open on this rank?
  LOGICAL :: readonly = .FALSE. !< File opened read-only?
  CHARACTER(LEN=OFT_PATH_SLEN) :: filename = '' !< Name of file
END TYPE hdf5_file
!------------------------------------------------------------------------------
!> State of a \ref oft_io::hdf5_quiet_begin call, passed to \ref oft_io::hdf5_quiet_end
!------------------------------------------------------------------------------
TYPE :: hdf5_err_state
  LOGICAL :: active = .FALSE. !< Did the call turn off error printing (needs matching end)?
END TYPE hdf5_err_state
!------------------------------------------------------------------------------
!> Information for XDMF plotting groups in HDF5 plot file
!------------------------------------------------------------------------------
type :: xdmf_plot_file
  integer(i4) :: n_ts = 0
  integer(i4) :: curr_ts = 0
  integer(i4) :: n_grids = 0
  character(LEN=OFT_PATH_SLEN) :: file_path = ''
  character(LEN=OFT_PATH_SLEN) :: group_name = ''
  character(LEN=OFT_PATH_SLEN) :: grid_names(10) = ''
CONTAINS
  PROCEDURE :: setup => xmdf_setup
  PROCEDURE :: add_mesh => xdmf_add_mesh
  PROCEDURE :: add_timestep => xdmf_add_timestep
  PROCEDURE :: clear_timesteps => xdmf_clear_timesteps
  PROCEDURE :: write_scalar => xdmf_write_scalar
  PROCEDURE :: write_vector => xdmf_write_vector
  GENERIC :: write => write_scalar, write_vector
end type xdmf_plot_file
!------------------------------------------------------------------------------
!> Write data to an HDF5 file
!------------------------------------------------------------------------------
INTERFACE hdf5_write
  MODULE PROCEDURE hdf5_write_string
  MODULE PROCEDURE hdf5_write_scalar_r8
  MODULE PROCEDURE hdf5_write_scalar_i4
  MODULE PROCEDURE hdf5_write_scalar_i8
  MODULE PROCEDURE hdf5_write_scalar_l
  MODULE PROCEDURE hdf5_write_1d_r8
  MODULE PROCEDURE hdf5_write_1d_i4
  MODULE PROCEDURE hdf5_write_1d_i8
  MODULE PROCEDURE hdf5_write_2d_r8
  MODULE PROCEDURE hdf5_write_2d_i4
  MODULE PROCEDURE hdf5_write_rst
END INTERFACE hdf5_write
!------------------------------------------------------------------------------
!> Read data from an HDF5 file
!------------------------------------------------------------------------------
INTERFACE hdf5_read
  MODULE PROCEDURE hdf5_read_string
  MODULE PROCEDURE hdf5_read_strings
  MODULE PROCEDURE hdf5_read_scalar_r8
  MODULE PROCEDURE hdf5_read_scalar_i4
  MODULE PROCEDURE hdf5_read_scalar_l
  MODULE PROCEDURE hdf5_read_1d_r8
  MODULE PROCEDURE hdf5_read_1d_i4
  MODULE PROCEDURE hdf5_read_2d_r8
  MODULE PROCEDURE hdf5_read_2d_i4
  MODULE PROCEDURE hdf5_read_rst
END INTERFACE hdf5_read
!---Global variables
INTEGER(i4) :: hdf5_fcount=0 !< Number of HDF5 fields
INTEGER(i4) :: hdf5_ts=0 !< Number of HDF5 time steps
INTEGER(i4), PARAMETER :: hdf5_nl=800 !< Maximum number of HDF5 fields
INTEGER(i4), PARAMETER :: hdf5_flen=40 !< Maximum size of HDF5 filenames
INTEGER(i4), PRIVATE :: hdf5_lib_count=0 !< Reference count for HDF5 Fortran interface
INTEGER(i4), PRIVATE :: hdf5_quiet_count=0 !< Number of active \ref oft_io::hdf5_quiet_begin calls
INTEGER(i4), PRIVATE, PARAMETER :: hdf5_chunk_tag=7140 !< MPI tag for serial HDF5 chunk transfers
!---Internal helpers
PRIVATE hdf5_err_state, hdf5_quiet_begin, hdf5_quiet_end, &
  hdf5_handle_begin, hdf5_handle_end, hdf5_remove_existing, hdf5_path_exists, hdf5_dset_sizes, &
  hdf5_dset_create, hdf5_dset_finish_write, hdf5_write_rst_fh, hdf5_read_rst_fh, hdf5_rst_dset_open, &
  hdf5_slab_rw, xdmf_open
#ifdef HAVE_PHDF5
PRIVATE hdf5_mpio_fapl
#endif
CONTAINS
!---------------------------------------------------------------------------------
!> Setup Open FUSION Toolkit binary I/O file
!---------------------------------------------------------------------------------
SUBROUTINE bin_file_setup(self,filename,desc)
CLASS(oft_bin_file), INTENT(inout) :: self
CHARACTER(LEN=*), INTENT(in) :: filename
CHARACTER(LEN=*), OPTIONAL, INTENT(in) :: desc
IF(LEN(filename)>OFT_PATH_SLEN)CALL oft_abort("Filename too long","bin_file_setup",__FILE__)
self%filename = filename
self%nfields = 0
self%ncomm = 0
self%nbytes = 0
IF(PRESENT(desc))THEN
  IF(LEN(desc)>LEN(self%filedesc))CALL oft_abort("Description too long","bin_file_setup",__FILE__)
  self%filedesc=desc
END IF
END SUBROUTINE bin_file_setup
!---------------------------------------------------------------------------------
!> Open Open FUSION Toolkit binary I/O file
!---------------------------------------------------------------------------------
SUBROUTINE bin_file_open(self)
CLASS(oft_bin_file), INTENT(inout) :: self
IF(self%header_written)THEN
  OPEN(NEWUNIT=self%io_unit,FILE=TRIM(self%filename),POSITION="APPEND",STATUS="OLD")
  WRITE(self%io_unit,*)
  WRITE(self%io_unit,'(A)')"--- BEGIN DATA ---"
  CLOSE(self%io_unit)
  OPEN(NEWUNIT=self%io_unit,FILE=TRIM(self%filename),FORM='UNFORMATTED', &
    POSITION="APPEND",STATUS="OLD",ACCESS="STREAM")
ELSE
  OPEN(NEWUNIT=self%io_unit,FILE=TRIM(self%filename),FORM='UNFORMATTED', &
    POSITION="APPEND",STATUS="OLD",ACCESS="STREAM")
END IF
self%header_written=.FALSE.
END SUBROUTINE bin_file_open
!---------------------------------------------------------------------------------
!> Close Open FUSION Toolkit binary I/O file
!---------------------------------------------------------------------------------
SUBROUTINE bin_file_close(self)
CLASS(oft_bin_file), INTENT(inout) :: self
CLOSE(self%io_unit)
END SUBROUTINE bin_file_close
!---------------------------------------------------------------------------------
!> Add field to Open FUSION Toolkit binary I/O file
!---------------------------------------------------------------------------------
SUBROUTINE bin_file_add(self,fieldname,type_str,desc,fsize)
CLASS(oft_bin_file), INTENT(inout) :: self !< File object
CHARACTER(LEN=*), INTENT(in) :: fieldname !< Field name to add
CHARACTER(LEN=2), INTENT(in) :: type_str !< Type of field
CHARACTER(LEN=*), OPTIONAL, INTENT(in) :: desc !< Description of field
INTEGER(i4), OPTIONAL, INTENT(in) :: fsize !< Size of field
INTEGER(i4) :: fsize_tmp
INTEGER(i4), POINTER, DIMENSION(:) :: sizes_tmp
CHARACTER(LEN=OFT_SLEN), POINTER, DIMENSION(:) :: names_tmp
CHARACTER(LEN=OFT_SLEN), POINTER, DIMENSION(:) :: desc_tmp
CHARACTER(LEN=2), POINTER, DIMENSION(:) :: types_tmp
IF((type_str(1:1)/='i').AND.(type_str(1:1)/='r'))THEN
  CALL oft_abort("Invalid field type", "bin_file_add", __FILE__)
END IF
!
fsize_tmp = 1
IF(PRESENT(fsize))fsize_tmp = fsize
IF(type_str(2:2)=='4')THEN
  self%nbytes = self%nbytes + 4*fsize_tmp
ELSE IF(type_str(2:2)=='8')THEN
  self%nbytes = self%nbytes + 8*fsize_tmp
ELSE
  CALL oft_abort("Invalid field size", "bin_file_add", __FILE__)
END IF
IF(LEN(fieldname)>OFT_SLEN)CALL oft_abort('Name too long', &
  "bin_file_add",__FILE__)
IF(PRESENT(desc))THEN
  IF(LEN(desc)>OFT_SLEN)CALL oft_abort('Description too long', &
    "bin_file_add",__FILE__)
END IF
!
IF(self%nfields>0)THEN
  sizes_tmp=>self%field_size
  names_tmp=>self%field_names
  types_tmp=>self%field_type
  desc_tmp=>self%field_desc
  ALLOCATE(self%field_size(self%nfields+1))
  ALLOCATE(self%field_names(self%nfields+1))
  ALLOCATE(self%field_type(self%nfields+1))
  ALLOCATE(self%field_desc(self%nfields+1))
  self%field_size(1:self%nfields)=sizes_tmp
  self%field_names(1:self%nfields)=names_tmp
  self%field_type(1:self%nfields)=types_tmp
  self%field_desc(1:self%nfields)=desc_tmp
  DEALLOCATE(sizes_tmp,names_tmp,types_tmp,desc_tmp)
ELSE
  ALLOCATE(self%field_size(self%nfields+1))
  ALLOCATE(self%field_names(self%nfields+1))
  ALLOCATE(self%field_type(self%nfields+1))
  ALLOCATE(self%field_desc(self%nfields+1))
END IF
self%nfields=self%nfields+1
self%field_names(self%nfields)=fieldname
self%field_type(self%nfields)=type_str
self%field_size(self%nfields)=fsize_tmp
IF(PRESENT(desc))THEN
  self%field_desc(self%nfields)=desc
ELSE
  self%field_desc(self%nfields)="No description"
END IF
END SUBROUTINE bin_file_add
!---------------------------------------------------------------------------------
!> Add comment to Open FUSION Toolkit binary I/O file
!---------------------------------------------------------------------------------
SUBROUTINE bin_file_add_comm(self,comment)
CLASS(oft_bin_file), INTENT(inout) :: self !< File object
CHARACTER(LEN=*), INTENT(in) :: comment !< Comment to add
CHARACTER(LEN=OFT_SLEN), POINTER, DIMENSION(:) :: comm_tmp
IF(LEN(comment)>OFT_SLEN)CALL oft_abort('Comment too long', &
  "bin_file_add_comm",__FILE__)
IF(self%ncomm>0)THEN
  comm_tmp=>self%comm_lines
  ALLOCATE(self%comm_lines(self%ncomm+1))
  self%comm_lines(1:self%ncomm)=comm_tmp
  DEALLOCATE(comm_tmp)
ELSE
  ALLOCATE(self%comm_lines(1))
END IF
self%ncomm=self%ncomm+1
self%comm_lines(self%ncomm)=comment
END SUBROUTINE bin_file_add_comm
!---------------------------------------------------------------------------------
!> Write header for Open FUSION Toolkit binary I/O file
!---------------------------------------------------------------------------------
SUBROUTINE bin_file_header(self)
CLASS(oft_bin_file), INTENT(inout) :: self
INTEGER(i4) :: i
INTEGER(i8) :: value(8)
!---Create file with binary format description
CALL DATE_AND_TIME(VALUES=value)
OPEN(NEWUNIT=self%io_unit,FILE=TRIM(self%filename))
100 FORMAT("# Created: ",I2,':',I2.2,':',I2.2,' on ',I2,"-",I2.2,"-",I4)
WRITE(self%io_unit,'(A)')"# Open FUSION Toolkit binary output"
WRITE(self%io_unit,'(2A)')"# Description: ",TRIM(self%filedesc)
WRITE(self%io_unit,100)value(5:7),value(2:3),value(1)
IF(self%ncomm>0)THEN
  WRITE(self%io_unit,'(A)')"# "
  WRITE(self%io_unit,'(A)')"# Comments:"
  DO i=1,self%ncomm
    WRITE(self%io_unit,'(2A)')"#  ",self%comm_lines
  END DO
END IF
WRITE(self%io_unit,*)
WRITE(self%io_unit,'(A,I6)')"nfields: ",self%nfields
!---Write out field names
WRITE(self%io_unit,'(A)',ADVANCE="NO")"fields: "
DO i=1,self%nfields
  WRITE(self%io_unit,'(2A)',ADVANCE="NO")TRIM(self%field_names(i))," "
END DO
WRITE(self%io_unit,*)
!---Write out field types
WRITE(self%io_unit,'(A)',ADVANCE="NO")"field_types: "
DO i=1,self%nfields
  WRITE(self%io_unit,'(2A)',ADVANCE="NO")TRIM(self%field_type(i))," "
END DO
WRITE(self%io_unit,*)
!---Write out field sizes
WRITE(self%io_unit,'(A)',ADVANCE="NO")"field_sizes: "
DO i=1,self%nfields
  WRITE(self%io_unit,'(I6,A)',ADVANCE="NO")self%field_size(i)," "
END DO
WRITE(self%io_unit,*)
!---Write descriptions
WRITE(self%io_unit,'(A)')"descriptions:"
DO i=1,self%nfields
  WRITE(self%io_unit,'(A,A,A)',ADVANCE="NO")"  - ",TRIM(self%field_names(i)),":"
  WRITE(self%io_unit,'(A,A)',ADVANCE="NO")" ",TRIM(self%field_desc(i))
  WRITE(self%io_unit,*)
END DO
WRITE(self%io_unit,*)
CLOSE(self%io_unit)
self%header_written=.TRUE.
END SUBROUTINE bin_file_header
!---------------------------------------------------------------------------------
!> Write single set of data to Open FUSION Toolkit binary I/O file
!---------------------------------------------------------------------------------
SUBROUTINE bin_file_write(self,data_i4,data_i8,data_r4,data_r8)
CLASS(oft_bin_file), INTENT(inout) :: self !< File object
INTEGER(i4), OPTIONAL, INTENT(in) :: data_i4(:) !< integer(i4) data
INTEGER(i8), OPTIONAL, INTENT(in) :: data_i8(:) !< integer(i8) data
REAL(r4), OPTIONAL, INTENT(in) :: data_r4(:) !< real(r4) data
REAL(r8), OPTIONAL, INTENT(in) :: data_r8(:) !< real(r8) data
WRITE(self%io_unit)self%nbytes
IF(PRESENT(data_i4))WRITE(self%io_unit)data_i4
IF(PRESENT(data_i8))WRITE(self%io_unit)data_i8
IF(PRESENT(data_r4))WRITE(self%io_unit)data_r4
IF(PRESENT(data_r8))WRITE(self%io_unit)data_r8
WRITE(self%io_unit)self%nfields
END SUBROUTINE bin_file_write
!---------------------------------------------------------------------------------
!> Flush I/O buffer for Open FUSION Toolkit binary I/O file
!---------------------------------------------------------------------------------
SUBROUTINE bin_file_flush(self)
CLASS(oft_bin_file), INTENT(inout) :: self
FLUSH(self%io_unit)
END SUBROUTINE bin_file_flush
!------------------------------------------------------------------------------
!> Needs docs
!------------------------------------------------------------------------------
subroutine xmdf_setup(self,group_name,basepath,persistent_space_tracking)
class(xdmf_plot_file), intent(inout) :: self
CHARACTER(LEN=*), intent(in) :: group_name !< Path to mesh in HDF5 file
CHARACTER(LEN=*), OPTIONAL, INTENT(in) :: basepath
LOGICAL, OPTIONAL, INTENT(in) :: persistent_space_tracking
integer :: error
TYPE(hdf5_file) :: fh
IF(PRESENT(basepath))THEN
  call execute_command_line('mkdir -p '//TRIM(basepath), exitstat=error)
  IF(error/=0)CALL oft_abort('Failed to create output directory: '//TRIM(basepath), &
    "xmdf_setup", __FILE__)
  self%file_path=TRIM(basepath)//"oft_xdmf."//hdf5_proc_str()//".h5"
ELSE
  self%file_path="oft_xdmf."//hdf5_proc_str()//".h5"
END IF
self%group_name=TRIM(group_name)
CALL string_to_lower(self%group_name)
CALL hdf5_open_file(fh,TRIM(self%file_path),create=.TRUE.,persistent_space_tracking=persistent_space_tracking)
CALL hdf5_create_group(TRIM(self%file_path),TRIM(self%group_name),handle=fh)
CALL hdf5_close_file(fh)
end subroutine xmdf_setup
!------------------------------------------------------------------------------
!> Needs docs
!------------------------------------------------------------------------------
subroutine xdmf_add_mesh(self,mesh_type,pt_list,cell_list,grid_name)
class(xdmf_plot_file), intent(inout) :: self
integer(i4), intent(in) :: mesh_type !< Mesh type flag (Tet/Tri or Hex/Quad)
real(r8), intent(in) :: pt_list(:,:) !< Point list [3,np]
integer(i4), intent(in) :: cell_list(:,:) !< Cell list [:,nc]
CHARACTER(LEN=*), intent(in) :: grid_name !< Path to mesh in HDF5 file
CHARACTER(LEN=OFT_PATH_SLEN) :: pathprefix,filename
CHARACTER(LEN=200) :: hdf5_path
integer(i4) :: i,ntrans(4),ierr,io_unit
TYPE(hdf5_file) :: fh
#ifdef HAVE_MPI
#ifdef OFT_MPI_F08
type(mpi_status) :: mpi_stat
#else
integer(i4) :: mpi_stat(MPI_STATUS_SIZE)
#endif
#endif
DEBUG_STACK_PUSH
self%n_grids=self%n_grids+1
self%grid_names(self%n_grids)=TRIM(grid_name)
CALL string_to_lower(self%grid_names(self%n_grids))
CALL xdmf_open(self,fh,"xdmf_add_mesh")
hdf5_path=TRIM(self%group_name)//"/"//TRIM(self%grid_names(self%n_grids))
CALL hdf5_create_group(TRIM(self%file_path),TRIM(hdf5_path),handle=fh)
CALL hdf5_write(mesh_type,TRIM(self%file_path),TRIM(hdf5_path)//"/TYPE",handle=fh)
CALL hdf5_write(pt_list,TRIM(self%file_path),TRIM(hdf5_path)//"/R",single_prec=.TRUE.,handle=fh)
CALL hdf5_write(cell_list,TRIM(self%file_path),TRIM(hdf5_path)//"/LC",handle=fh)
#ifdef HAVE_MPI
CALL hdf5_write(oft_env%nprocs,TRIM(self%file_path),TRIM(hdf5_path)//"/NBLOCKS",handle=fh)
#endif
!---Create static storage
CALL hdf5_create_group(TRIM(self%file_path),TRIM(hdf5_path)//"/"//hdf5_ts_str(0),handle=fh)
CALL hdf5_close_file(fh)
DEBUG_STACK_POP
end subroutine xdmf_add_mesh
!------------------------------------------------------------------------------
!> Adds a timestep to the dump metadata file.
!!
!! Subsequent output will be added to this timestep until another call
!! to this subroutine
!------------------------------------------------------------------------------
subroutine xdmf_add_timestep(self,t)
class(xdmf_plot_file), intent(inout) :: self
real(r8), intent(in) :: t !< Time value
integer(i4) :: i
CHARACTER(LEN=200) :: hdf5_path
TYPE(hdf5_file) :: fh
DEBUG_STACK_PUSH
if(oft_debug_print(1))write(*,'(2A,ES11.4)')oft_indent,'Creating plot time: ',t
CALL xdmf_open(self,fh,"xdmf_add_timestep")
self%n_ts=self%n_ts+1
DO i=1,self%n_grids
  hdf5_path=TRIM(self%group_name)//"/"//TRIM(self%grid_names(i))//"/"//TRIM(hdf5_ts_str(self%n_ts))
  CALL hdf5_create_group(TRIM(self%file_path),TRIM(hdf5_path),handle=fh)
  CALL hdf5_write(t,TRIM(self%file_path),TRIM(hdf5_path)//"/TIME",handle=fh)
END DO
CALL hdf5_close_file(fh)
DEBUG_STACK_POP
end subroutine xdmf_add_timestep
!------------------------------------------------------------------------------
!> Clear existing timesteps and reset to static fields
!------------------------------------------------------------------------------
subroutine xdmf_clear_timesteps(self,clear_static)
class(xdmf_plot_file), intent(inout) :: self
logical, optional, intent(in) :: clear_static !< Clear static fields as well?
integer(i4) :: j,i,istart
CHARACTER(LEN=200) :: hdf5_path
integer(HSSIZE_T) :: file_sizes(2)
TYPE(hdf5_file) :: fh
DEBUG_STACK_PUSH
istart=1
IF(PRESENT(clear_static))THEN
  IF(clear_static)istart=0
END IF
if(oft_debug_print(1))write(*,'(2A,I6,A)')oft_indent,'Clearing ',self%n_ts+(1-istart),' existing timesteps'
CALL xdmf_open(self,fh,"xdmf_clear_timesteps")
DO i=istart,self%n_ts
  DO j=1,self%n_grids
    hdf5_path=TRIM(self%group_name)//"/"//TRIM(self%grid_names(j))//"/"//TRIM(hdf5_ts_str(i))
    CALL hdf5_delete_obj(TRIM(self%file_path),TRIM(hdf5_path),handle=fh)
  END DO
END DO
self%n_ts=0
IF(istart==0)THEN
  DO j=1,self%n_grids
    hdf5_path=TRIM(self%group_name)//"/"//TRIM(self%grid_names(j))
    CALL hdf5_create_group(TRIM(self%file_path),TRIM(hdf5_path)//"/"//hdf5_ts_str(0),handle=fh)
  END DO
END IF
CALL hdf5_close_file(fh)
if(oft_debug_print(2))THEN
  file_sizes = hdf5_file_size(TRIM(self%file_path))
  write(*,'(2A,ES14.6,A,ES14.6,A)')oft_indent,'Freed ',REAL(file_sizes(2),8)/1.d6,' of ',REAL(file_sizes(1),8)/1.d6,' [MB]'
end if
DEBUG_STACK_POP
end subroutine xdmf_clear_timesteps
!------------------------------------------------------------------------------
!> Write scalar field to plot file
!------------------------------------------------------------------------------
subroutine xdmf_write_scalar(self,data,grid_name,path,centering,single_prec)
class(xdmf_plot_file), intent(in) :: self
real(r8), intent(in) :: data(:) !< Scalar data
CHARACTER(LEN=*), intent(in) :: grid_name !< Grid name
character(LEN=*), intent(in) :: path !< Name of the output field
integer(i4), intent(in) :: centering !< Centering of data (1-> vertex; 2-> cell)
logical, optional, intent(in) :: single_prec !< Save as single precision?
CHARACTER(LEN=OFT_PATH_SLEN) :: hdf5_path,grid_lower
CHARACTER(LEN=80) :: attr_data,cent_data
TYPE(hdf5_file) :: fh
SELECT CASE(centering)
  CASE(1)
    cent_data='Node'
  CASE(2)
    cent_data='Cell'
  CASE DEFAULT
    CALL oft_abort('Unknown field centering','xdmf_write_scalar',__FILE__)
END SELECT
grid_lower = TRIM(grid_name)
CALL string_to_lower(grid_lower)
hdf5_path=TRIM(self%group_name)//"/"//TRIM(grid_lower)//"/"//TRIM(hdf5_ts_str(self%n_ts))
CALL xdmf_open(self,fh,"xdmf_write_scalar")
IF(.NOT.hdf5_field_exist(TRIM(self%file_path),TRIM(hdf5_path),handle=fh))CALL oft_abort("Timestep does not exist", &
  "xdmf_write_scalar",__FILE__)
hdf5_path=TRIM(hdf5_path)//"/"//TRIM(path)
CALL hdf5_write(data,TRIM(self%file_path),TRIM(hdf5_path),single_prec,handle=fh)
attr_data='Scalar'
CALL hdf5_add_string_attribute(TRIM(self%file_path),TRIM(hdf5_path),'TYPE',[attr_data],handle=fh)
CALL hdf5_add_string_attribute(TRIM(self%file_path),TRIM(hdf5_path),'CENTERING',[cent_data],handle=fh)
CALL hdf5_close_file(fh)
end subroutine xdmf_write_scalar
!------------------------------------------------------------------------------
!> Write vector field to plot file
!------------------------------------------------------------------------------
subroutine xdmf_write_vector(self,data,grid_name,path,centering,single_prec)
class(xdmf_plot_file), intent(in) :: self
real(r8), intent(in) :: data(:,:) !< Vector data
CHARACTER(LEN=*), intent(in) :: grid_name !< Grid name
character(LEN=*), intent(in) :: path !< Name of the output field
integer(i4), intent(in) :: centering !< Centering of data (1-> vertex; 2-> cell)
logical, optional, intent(in) :: single_prec !< Save as single precision?
CHARACTER(LEN=OFT_PATH_SLEN) :: hdf5_path,grid_lower
CHARACTER(LEN=80) :: attr_data,cent_data
TYPE(hdf5_file) :: fh
SELECT CASE(centering)
  CASE(1)
    cent_data='Node'
  CASE(2)
    cent_data='Cell'
  CASE DEFAULT
    CALL oft_abort('Unknown field centering','xdmf_write_vector',__FILE__)
END SELECT
grid_lower = TRIM(grid_name)
CALL string_to_lower(grid_lower)
hdf5_path=TRIM(self%group_name)//"/"//TRIM(grid_lower)//"/"//TRIM(hdf5_ts_str(self%n_ts))
CALL xdmf_open(self,fh,"xdmf_write_vector")
IF(.NOT.hdf5_field_exist(TRIM(self%file_path),TRIM(hdf5_path),handle=fh))CALL oft_abort("Timestep does not exist", &
  "xdmf_write_vector",__FILE__)
hdf5_path=TRIM(hdf5_path)//"/"//TRIM(path)
CALL hdf5_write(data,TRIM(self%file_path),TRIM(hdf5_path),single_prec,handle=fh)
attr_data='Vector'
CALL hdf5_add_string_attribute(TRIM(self%file_path),TRIM(hdf5_path),'TYPE',[attr_data],handle=fh)
CALL hdf5_add_string_attribute(TRIM(self%file_path),TRIM(hdf5_path),'CENTERING',[cent_data],handle=fh)
CALL hdf5_close_file(fh)
end subroutine xdmf_write_vector
!------------------------------------------------------------------------------
!> Open the (per-rank) plot file of an \ref oft_io::xdmf_plot_file with a local handle
!!
!! Aborts if the file does not exist. The handle must be closed with
!! \ref oft_io::hdf5_close_file.
!------------------------------------------------------------------------------
SUBROUTINE xdmf_open(self,fh,routine)
CLASS(xdmf_plot_file), INTENT(in) :: self !< Plot file object
TYPE(hdf5_file), INTENT(inout) :: fh !< Handle for plot file
CHARACTER(LEN=*), INTENT(in) :: routine !< Name of calling routine (for errors)
LOGICAL :: success
IF(.NOT.oft_file_exist(TRIM(self%file_path)))CALL oft_abort("File does not exist",routine,__FILE__)
CALL hdf5_open_file(fh,TRIM(self%file_path),success=success)
IF(.NOT.success)CALL oft_abort("Error opening plot file: "//TRIM(self%file_path),routine,__FILE__)
END SUBROUTINE xdmf_open
!------------------------------------------------------------------------------
!> Get processor rank as string for HDF5 I/O
!------------------------------------------------------------------------------
FUNCTION hdf5_proc_str(proc_ind) RESULT(proc_str)
INTEGER(i4), OPTIONAL, INTENT(in) :: proc_ind
CHARACTER(LEN=OFT_MPI_PLEN) :: proc_str
100 FORMAT (I OFT_MPI_PLEN.OFT_MPI_PLEN)
IF(PRESENT(proc_ind))THEN
  WRITE(proc_str,100)proc_ind+1
ELSE
  WRITE(proc_str,100)oft_env%rank+1
END IF
END FUNCTION hdf5_proc_str
!------------------------------------------------------------------------------
!> Get timestep index as string for HDF5 I/O
!------------------------------------------------------------------------------
FUNCTION hdf5_ts_str(ts_in) RESULT(ts_str)
INTEGER(i4), OPTIONAL, INTENT(in) :: ts_in
CHARACTER(LEN=OFT_MPI_PLEN) :: ts_str
100 FORMAT (I OFT_MPI_PLEN.OFT_MPI_PLEN)
IF(PRESENT(ts_in))THEN
  WRITE(ts_str,100)ts_in
ELSE
  WRITE(ts_str,100)hdf5_ts
END IF
END FUNCTION hdf5_ts_str
!------------------------------------------------------------------------------
!> Test for exitence of a file
!!
!! @result Logical flag indicating existence
!------------------------------------------------------------------------------
FUNCTION oft_file_exist(filepath) RESULT(exists)
CHARACTER(LEN=*), INTENT(in) :: filepath !< Path to file
LOGICAL :: exists
INQUIRE(FILE=TRIM(filepath),EXIST=exists)
END FUNCTION oft_file_exist
!------------------------------------------------------------------------------
!> Get the size and free space of an HDF5 file
!!
!! @result File size and free space in bytes (-1 if file could not be opened)
!------------------------------------------------------------------------------
FUNCTION hdf5_file_size(filepath) RESULT(sizes)
CHARACTER(LEN=*), INTENT(in) :: filepath !< Path to file
INTEGER(i4) :: error
INTEGER(HID_T) :: file_id
INTEGER(HSSIZE_T) :: sizes(2)
sizes=-1
IF(.NOT.oft_file_exist(filepath))RETURN
DEBUG_STACK_PUSH
!---Try to open file as HDF5 file
CALL hdf5_lib_init
CALL h5fopen_f(TRIM(filepath), H5F_ACC_RDONLY_F, file_id, error)
IF(error==0)THEN
  CALL h5fget_filesize_f(file_id,sizes(1),error)
  IF(error/=0)sizes(1)=-1
  CALL h5fget_freespace_f(file_id,sizes(2),error)
  IF(error/=0)sizes(2)=-1
  CALL h5fclose_f(file_id, error)
END IF
CALL hdf5_lib_finalize
DEBUG_STACK_POP
END FUNCTION hdf5_file_size
!------------------------------------------------------------------------------
!> Initialize the HDF5 Fortran interface (reference counted)
!!
!! Every call must be matched by a call to \ref oft_io::hdf5_lib_finalize.
!! The interface is only initialized by the first call and closed by the matching
!! last call to \ref oft_io::hdf5_lib_finalize, so nested use (eg. while a
!! \ref oft_io::hdf5_file handle is open) does not invalidate HDF5 identifiers.
!------------------------------------------------------------------------------
SUBROUTINE hdf5_lib_init()
INTEGER(i4) :: error
IF(hdf5_lib_count==0)THEN
  CALL h5open_f(error)
  IF(error/=0)CALL oft_abort('Error initializing HDF5 interface','hdf5_lib_init',__FILE__)
END IF
hdf5_lib_count=hdf5_lib_count+1
END SUBROUTINE hdf5_lib_init
!------------------------------------------------------------------------------
!> Release the HDF5 Fortran interface (reference counted)
!!
!! See \ref oft_io::hdf5_lib_init
!------------------------------------------------------------------------------
SUBROUTINE hdf5_lib_finalize()
INTEGER(i4) :: error
IF(hdf5_lib_count<=0)RETURN
hdf5_lib_count=hdf5_lib_count-1
IF(hdf5_lib_count==0)CALL h5close_f(error)
END SUBROUTINE hdf5_lib_finalize
!------------------------------------------------------------------------------
!> Turn off automatic printing of HDF5 errors
!!
!! Must be paired with \ref oft_io::hdf5_quiet_end. Calls may be nested: printing is
!! turned off by the first call and only turned back on when the matching last call to
!! \ref oft_io::hdf5_quiet_end is made, so an inner call never re-enables printing while
!! an outer call still needs it off. Has no effect if `quiet=.FALSE.` or the HDF5
!! interface is not initialized on this rank.
!!
!! @note Printing is only controlled through these routines within OFT, so their count
!! is the only state that needs to be tracked.
!------------------------------------------------------------------------------
SUBROUTINE hdf5_quiet_begin(state,quiet)
TYPE(hdf5_err_state), INTENT(out) :: state !< State of this call
LOGICAL, INTENT(in) :: quiet !< Turn off error printing?
INTEGER(i4) :: error
INTEGER(i4), PARAMETER :: print_off=0
state%active=.FALSE.
IF((.NOT.quiet).OR.(hdf5_lib_count<=0))RETURN
IF(hdf5_quiet_count==0)CALL h5eset_auto_f(print_off, error)
hdf5_quiet_count=hdf5_quiet_count+1
state%active=.TRUE.
END SUBROUTINE hdf5_quiet_begin
!------------------------------------------------------------------------------
!> End a \ref oft_io::hdf5_quiet_begin call, turning printing back on if no other calls
!! are active
!------------------------------------------------------------------------------
SUBROUTINE hdf5_quiet_end(state)
TYPE(hdf5_err_state), INTENT(inout) :: state !< State of matching begin call
INTEGER(i4) :: error
INTEGER(i4), PARAMETER :: print_on=1
IF(.NOT.state%active)RETURN
hdf5_quiet_count=MAX(hdf5_quiet_count-1,0)
IF((hdf5_quiet_count==0).AND.(hdf5_lib_count>0))CALL h5eset_auto_f(print_on, error)
state%active=.FALSE.
END SUBROUTINE hdf5_quiet_end
!------------------------------------------------------------------------------
!> Is this rank responsible for non-distributed data in a file handle?
!!
!! @result `.TRUE.` for local handles, or rank 0 for global handles
!------------------------------------------------------------------------------
FUNCTION hdf5_is_root(handle) RESULT(is_root)
TYPE(hdf5_file), INTENT(in) :: handle !< File handle
LOGICAL :: is_root
is_root=handle%local.OR.(oft_env%rank==0)
END FUNCTION hdf5_is_root
#ifdef HAVE_PHDF5
!------------------------------------------------------------------------------
!> Create a file access property list for MPI-IO on `oft_env%comm`
!------------------------------------------------------------------------------
SUBROUTINE hdf5_mpio_fapl(plist_id)
INTEGER(HID_T), INTENT(out) :: plist_id !< Property list (must be closed by caller)
INTEGER(i4) :: error
CALL h5pcreate_f(H5P_FILE_ACCESS_F, plist_id, error)
IF(error/=0)CALL oft_abort('Error creating property list','hdf5_mpio_fapl',__FILE__)
#ifdef OFT_MPI_F08
CALL h5pset_fapl_mpio_f(plist_id, oft_env%comm%MPI_VAL, MPI_INFO_NULL%MPI_VAL, error)
#else
CALL h5pset_fapl_mpio_f(plist_id, oft_env%comm, MPI_INFO_NULL, error)
#endif
IF(error/=0)CALL oft_abort('Error setting MPI-IO driver','hdf5_mpio_fapl',__FILE__)
END SUBROUTINE hdf5_mpio_fapl
#endif
!------------------------------------------------------------------------------
!> Test for existence of an object in an open HDF5 file
!!
!! Each level of `path` is checked in turn so that missing groups do not
!! produce HDF5 errors.
!!
!! @result Logical flag indicating existence of object
!------------------------------------------------------------------------------
FUNCTION hdf5_path_exists(file_id,path,warn_case) RESULT(exists)
INTEGER(HID_T), INTENT(in) :: file_id !< Open HDF5 file
CHARACTER(LEN=*), INTENT(in) :: path !< Path of object in file
LOGICAL, INTENT(in) :: warn_case !< Warn if a lowercase variant of the path exists?
INTEGER(i4) :: error,subpath
LOGICAL :: exists,exists_lc
CHARACTER(LEN=:), ALLOCATABLE :: path_lc
exists=.TRUE.
DO subpath=1,LEN_TRIM(path)
  IF(.NOT.exists)EXIT
  IF(subpath<LEN_TRIM(path).AND.path(subpath:subpath)/="/")CYCLE
  CALL h5lexists_f(file_id, "/"//path(1:subpath), exists, error)
  IF(error/=0)exists=.FALSE.
END DO
!---Check for lowercase variant of path (HDF5 is case sensitive)
IF((.NOT.exists).AND.warn_case)THEN
  path_lc=TRIM(path)
  CALL string_to_lower(path_lc)
  exists_lc=.TRUE.
  DO subpath=1,LEN_TRIM(path)
    IF(.NOT.exists_lc)EXIT
    IF(subpath<LEN_TRIM(path).AND.path(subpath:subpath)/="/")CYCLE
    CALL h5lexists_f(file_id, "/"//path_lc(1:subpath), exists_lc, error)
    IF(error/=0)exists_lc=.FALSE.
  END DO
  IF(exists_lc)THEN
    CALL oft_warn('Case variant of path exists in HDF5 file: '//TRIM(path))
  END IF
END IF
END FUNCTION hdf5_path_exists
!------------------------------------------------------------------------------
!> Open (or create) an HDF5 file and return a handle for use with other routines
!!
!! The handle can be passed to \ref oft_io::hdf5_write, \ref oft_io::hdf5_read,
!! \ref oft_io::hdf5_field_exist, and related routines (`handle=` argument) to perform
!! several operations on a file while only opening and closing it once. The handle must be
!! closed with \ref oft_io::hdf5_close_file.
!!
!! With `local=.FALSE.` this call, all calls using the handle, and
!! \ref oft_io::hdf5_close_file are collective over `oft_env%comm`. See
!! \ref oft_io::hdf5_file for details.
!------------------------------------------------------------------------------
SUBROUTINE hdf5_open_file(handle,filename,create,readonly,local,persistent_space_tracking,success,wait)
TYPE(hdf5_file), INTENT(inout) :: handle !< File handle
CHARACTER(LEN=*), INTENT(in) :: filename !< Name of file
LOGICAL, OPTIONAL, INTENT(in) :: create !< Create a new file, replacing any existing file (default: `.FALSE.`)
LOGICAL, OPTIONAL, INTENT(in) :: readonly !< Open existing file read-only (default: `.FALSE.`)
!> Use handle on this rank only (default: `.TRUE.`)? Otherwise the handle is shared by
!! (and must be opened on) all ranks.
LOGICAL, OPTIONAL, INTENT(in) :: local
LOGICAL, OPTIONAL, INTENT(in) :: persistent_space_tracking !< Track free space in new file (default: `.FALSE.`)
LOGICAL, OPTIONAL, INTENT(out) :: success !< File opened successfully? (abort on failure if not present)
!> Wait up to `OFT_HDF5_WAIT` seconds for an existing file to become visible (global handles
!! only). By default this is only done when opening an existing file for writing, where the
!! file may have just been created on another node. Otherwise a missing file fails immediately.
LOGICAL, OPTIONAL, INTENT(in) :: wait
INTEGER(i4) :: i,nwait,error,ierr
INTEGER(HID_T) :: fapl_id,fcpl_id
INTEGER(HSIZE_T) :: zero_size = 0
LOGICAL :: do_create,do_readonly,do_local,do_wait,track_free,ok,ok_local
TYPE(hdf5_err_state) :: err_state
DEBUG_STACK_PUSH
IF(handle%is_open)CALL oft_abort('Handle already open for file: '//TRIM(handle%filename), &
  'hdf5_open_file',__FILE__)
do_create=.FALSE.
IF(PRESENT(create))do_create=create
do_readonly=.FALSE.
IF(PRESENT(readonly))do_readonly=readonly
do_local=.TRUE.
IF(PRESENT(local))do_local=local
do_wait=.NOT.do_readonly
IF(PRESENT(wait))do_wait=wait
IF(do_create.AND.do_readonly)CALL oft_abort('Cannot create a read-only file','hdf5_open_file',__FILE__)
IF(LEN_TRIM(filename)>OFT_PATH_SLEN)CALL oft_abort('Filename too long: '//TRIM(filename), &
  'hdf5_open_file',__FILE__)
!---Setup handle
handle%filename=TRIM(filename)
handle%local=do_local
handle%readonly=do_readonly
handle%mpio=.FALSE.
#ifdef HAVE_PHDF5
handle%mpio=(.NOT.do_local).AND.(oft_env%nprocs>1)
#endif
handle%has_id=handle%mpio.OR.hdf5_is_root(handle)
handle%id=-1
IF(do_create.AND.oft_debug_print(1).AND.hdf5_is_root(handle))WRITE(*,'(3A)')oft_indent, &
  'Creating HDF5 output file: ',TRIM(filename)
!---Check that an existing file is visible on each rank that will open it: all ranks with
!---MPI-IO, otherwise only rank 0 (optionally waiting in case it was created on another node)
ok=.TRUE.
IF((.NOT.do_local).AND.(.NOT.do_create))THEN
  nwait=1
  IF(do_wait)nwait=MAX(1,OFT_HDF5_WAIT)
  IF(handle%has_id)THEN
    DO i=1,nwait
      ok=oft_file_exist(filename)
      IF(ok.OR.(i==nwait))EXIT
      error=oft_sleep(1)
    END DO
  END IF
  ok=oft_mpi_and(ok)
END IF
!---Open/create file
IF(ok.AND.handle%has_id)THEN
  CALL hdf5_lib_init
  CALL hdf5_quiet_begin(err_state,PRESENT(success))
  fapl_id=H5P_DEFAULT_F
#ifdef HAVE_PHDF5
  IF(handle%mpio)CALL hdf5_mpio_fapl(fapl_id)
#endif
  IF(do_create)THEN
    fcpl_id=H5P_DEFAULT_F
    track_free=.FALSE.
    IF(PRESENT(persistent_space_tracking))track_free=persistent_space_tracking
    IF(track_free)THEN
#if defined(OFT_HDF5_FS_TRACK)
      CALL h5pcreate_f(H5P_FILE_CREATE_F,fcpl_id,ierr)
      IF(ierr==0)THEN
        CALL h5pset_file_space_strategy_f(fcpl_id,H5F_FSPACE_STRATEGY_FSM_AGGR_F,.TRUE.,zero_size,ierr)
      ELSE
        fcpl_id=H5P_DEFAULT_F
      END IF
#else
      IF(hdf5_is_root(handle))CALL oft_warn('HDF5 free space tracking requires HDF5 v1.14.3+')
#endif
    END IF
    CALL h5fcreate_f(TRIM(filename),H5F_ACC_TRUNC_F,handle%id,error, &
      creation_prp=fcpl_id,access_prp=fapl_id)
    IF(fcpl_id/=H5P_DEFAULT_F)CALL h5pclose_f(fcpl_id,ierr)
  ELSE
    IF(do_readonly)THEN
      CALL h5fopen_f(TRIM(filename),H5F_ACC_RDONLY_F,handle%id,error,access_prp=fapl_id)
    ELSE
      CALL h5fopen_f(TRIM(filename),H5F_ACC_RDWR_F,handle%id,error,access_prp=fapl_id)
    END IF
  END IF
  ok=(error==0)
  IF(fapl_id/=H5P_DEFAULT_F)CALL h5pclose_f(fapl_id,ierr)
  CALL hdf5_quiet_end(err_state)
  IF(.NOT.ok)CALL hdf5_lib_finalize
END IF
!---Make result consistent across ranks
IF(.NOT.do_local)THEN
  ok_local=ok
  ok=oft_mpi_and(ok)
  IF(ok_local.AND.(.NOT.ok).AND.handle%has_id)THEN
    CALL h5fclose_f(handle%id,ierr)
    CALL hdf5_lib_finalize
  END IF
END IF
IF(.NOT.ok)THEN
  handle%id=-1
  handle%has_id=.FALSE.
  handle%mpio=.FALSE.
  handle%is_open=.FALSE.
  IF(PRESENT(success))THEN
    success=.FALSE.
    DEBUG_STACK_POP
    RETURN
  END IF
  IF(do_create)THEN
    CALL oft_abort('Error creating file: '//TRIM(filename),'hdf5_open_file',__FILE__)
  ELSE
    CALL oft_abort('Error opening file: '//TRIM(filename),'hdf5_open_file',__FILE__)
  END IF
END IF
handle%is_open=.TRUE.
IF(PRESENT(success))success=.TRUE.
DEBUG_STACK_POP
END SUBROUTINE hdf5_open_file
!------------------------------------------------------------------------------
!> Close an HDF5 file handle opened with \ref oft_io::hdf5_open_file
!!
!! Collective for global handles (`local=.FALSE.`)
!------------------------------------------------------------------------------
SUBROUTINE hdf5_close_file(handle)
TYPE(hdf5_file), INTENT(inout) :: handle !< File handle
INTEGER(i4) :: error
IF(.NOT.handle%is_open)RETURN
DEBUG_STACK_PUSH
IF(handle%has_id)THEN
  CALL h5fclose_f(handle%id,error)
  IF(error/=0)CALL oft_warn('Error closing file: '//TRIM(handle%filename))
  CALL hdf5_lib_finalize
END IF
!---Ensure file is complete before any rank proceeds
IF(.NOT.handle%local)CALL oft_mpi_barrier(error)
handle%id=-1
handle%is_open=.FALSE.
handle%has_id=.FALSE.
handle%mpio=.FALSE.
DEBUG_STACK_POP
END SUBROUTINE hdf5_close_file
!------------------------------------------------------------------------------
!> Get file handle for an operation, either from an existing handle or by opening the file
!!
!! Must be paired with \ref oft_io::hdf5_handle_end
!------------------------------------------------------------------------------
SUBROUTINE hdf5_handle_begin(fh,filename,routine,handle,write_access,ok)
TYPE(hdf5_file), INTENT(out) :: fh !< Handle to use for operation
CHARACTER(LEN=*), INTENT(in) :: filename !< Name of file (used if `handle` is not present)
CHARACTER(LEN=*), INTENT(in) :: routine !< Name of calling routine (for errors)
TYPE(hdf5_file), OPTIONAL, INTENT(in) :: handle !< Existing open handle
LOGICAL, INTENT(in) :: write_access !< Write access required?
LOGICAL, OPTIONAL, INTENT(out) :: ok !< File available? (abort on failure if not present)
IF(PRESENT(handle))THEN
  IF(.NOT.handle%is_open)CALL oft_abort('File handle is not open',routine,__FILE__)
  IF(write_access.AND.handle%readonly)CALL oft_abort('File opened read-only: '//TRIM(handle%filename), &
    routine,__FILE__)
  fh=handle
  IF(PRESENT(ok))ok=.TRUE.
ELSE IF(PRESENT(ok))THEN
  CALL hdf5_open_file(fh,filename,readonly=(.NOT.write_access),success=ok)
ELSE
  CALL hdf5_open_file(fh,filename,readonly=(.NOT.write_access))
END IF
END SUBROUTINE hdf5_handle_begin
!------------------------------------------------------------------------------
!> Finish operation started with \ref oft_io::hdf5_handle_begin
!!
!! Closes the file if it was opened by \ref oft_io::hdf5_handle_begin
!------------------------------------------------------------------------------
SUBROUTINE hdf5_handle_end(fh,handle)
TYPE(hdf5_file), INTENT(inout) :: fh !< Handle used for operation
TYPE(hdf5_file), OPTIONAL, INTENT(in) :: handle !< Existing open handle
IF(.NOT.PRESENT(handle))CALL hdf5_close_file(fh)
END SUBROUTINE hdf5_handle_end
!------------------------------------------------------------------------------
!> Remove existing object before it is (re)written
!!
!! Called on all ranks with the file open (deleting links is collective with MPI-IO)
!------------------------------------------------------------------------------
SUBROUTINE hdf5_remove_existing(fh,path)
TYPE(hdf5_file), INTENT(in) :: fh !< File handle
CHARACTER(LEN=*), INTENT(in) :: path !< Path of object in file
INTEGER(i4) :: error
IF(.NOT.fh%has_id)RETURN
IF(hdf5_path_exists(fh%id,path,hdf5_is_root(fh)))THEN
  IF(hdf5_is_root(fh))CALL oft_warn('Overwriting existing object "'//TRIM(path)//'" in file '//TRIM(fh%filename))
  CALL h5ldelete_f(fh%id, "/"//TRIM(path), error)
  IF(error/=0)CALL oft_abort('Error deleting object "'//TRIM(path)//'" in file '//TRIM(fh%filename), &
    'hdf5_remove_existing',__FILE__)
END IF
END SUBROUTINE hdf5_remove_existing
!------------------------------------------------------------------------------
!> Create a new dataset for writing, replacing any existing object
!!
!! Called on all ranks with the file open (dataset creation is collective with MPI-IO).
!! Aborts on failure.
!------------------------------------------------------------------------------
SUBROUTINE hdf5_dset_create(fh,path,type_id,dims,dset_id,routine)
TYPE(hdf5_file), INTENT(in) :: fh !< File handle
CHARACTER(LEN=*), INTENT(in) :: path !< Path of dataset in file
INTEGER(HID_T), INTENT(in) :: type_id !< HDF5 datatype of dataset
INTEGER(HSIZE_T), INTENT(in) :: dims(:) !< Dimensions of dataset
INTEGER(HID_T), INTENT(out) :: dset_id !< Dataset identifier (must be closed by caller)
CHARACTER(LEN=*), INTENT(in) :: routine !< Name of calling routine (for errors)
INTEGER(i4) :: error,ierr
INTEGER(HID_T) :: dspace_id
CALL hdf5_remove_existing(fh,path)
CALL h5screate_simple_f(SIZE(dims), dims, dspace_id, error)
IF(error/=0)CALL oft_abort('Error creating dataspace for "'//TRIM(path)//'" in file ' &
  //TRIM(fh%filename),routine,__FILE__)
CALL h5dcreate_f(fh%id, "/"//TRIM(path), type_id, dspace_id, dset_id, error)
CALL h5sclose_f(dspace_id, ierr)
IF(error/=0)CALL oft_abort('Error creating dataset "'//TRIM(path)//'" in file ' &
  //TRIM(fh%filename),routine,__FILE__)
END SUBROUTINE hdf5_dset_create
!------------------------------------------------------------------------------
!> Close a dataset created by \ref oft_io::hdf5_dset_create and check for write errors
!------------------------------------------------------------------------------
SUBROUTINE hdf5_dset_finish_write(fh,path,dset_id,write_error,routine)
TYPE(hdf5_file), INTENT(in) :: fh !< File handle
CHARACTER(LEN=*), INTENT(in) :: path !< Path of dataset in file
INTEGER(HID_T), INTENT(inout) :: dset_id !< Dataset identifier
INTEGER(i4), INTENT(in) :: write_error !< Error flag from write operation
CHARACTER(LEN=*), INTENT(in) :: routine !< Name of calling routine (for errors)
INTEGER(i4) :: error
CALL h5dclose_f(dset_id, error)
IF(write_error/=0)CALL oft_abort('Error writing dataset "'//TRIM(path)//'" in file ' &
  //TRIM(fh%filename),routine,__FILE__)
END SUBROUTINE hdf5_dset_finish_write
!------------------------------------------------------------------------------
!> Test for exitence of a field in a HDF5 file
!!
!! @result Logical flag indicating existence of field and file
!------------------------------------------------------------------------------
FUNCTION hdf5_field_exist(filepath,path,handle) RESULT(exists)
CHARACTER(LEN=*), INTENT(in) :: filepath !< Path to file
CHARACTER(LEN=*), INTENT(in) :: path !< Path of field in file
TYPE(hdf5_file), OPTIONAL, INTENT(in) :: handle !< Open file handle (optional)
LOGICAL :: exists
TYPE(hdf5_file) :: fh
IF(.NOT.PRESENT(handle))THEN
  exists=oft_file_exist(filepath)
  IF(.NOT.exists)RETURN
END IF
DEBUG_STACK_PUSH
CALL hdf5_handle_begin(fh,filepath,'hdf5_field_exist',handle,.FALSE.,exists)
IF(exists.AND.fh%has_id)exists=hdf5_path_exists(fh%id,path,hdf5_is_root(fh))
IF(.NOT.fh%local)CALL oft_mpi_bcast(exists)
CALL hdf5_handle_end(fh,handle)
DEBUG_STACK_POP
END FUNCTION hdf5_field_exist
!------------------------------------------------------------------------------
!> Get dimensions of a dataset in an open HDF5 file
!!
!! On failure `ndims<0` and `dim_sizes` is not allocated
!------------------------------------------------------------------------------
SUBROUTINE hdf5_dset_sizes(file_id,path,ndims,dim_sizes)
INTEGER(HID_T), INTENT(in) :: file_id !< Open HDF5 file
CHARACTER(LEN=*), INTENT(in) :: path !< Path of field in file
INTEGER(i4), INTENT(out)  :: ndims !< Number of dimensions in field (<0 on error)
INTEGER(i4), ALLOCATABLE, DIMENSION(:), INTENT(out) :: dim_sizes !< Size of each dimension
INTEGER(i4) :: error,ndims_tmp
INTEGER(HSIZE_T), ALLOCATABLE, DIMENSION(:) :: tmp_sizes,maxdims
INTEGER(HID_T) :: dset_id,dspace_id
ndims=-3
CALL h5dopen_f(file_id, "/"//TRIM(path), dset_id, error)
IF(error/=0)RETURN
CALL h5dget_space_f(dset_id, dspace_id, error)
IF(error/=0)THEN
  ndims=-4
ELSE
  CALL h5sget_simple_extent_ndims_f(dspace_id, ndims_tmp, error)
  IF(error/=0)THEN
    ndims=-5
  ELSE
    ALLOCATE(tmp_sizes(ndims_tmp),maxdims(ndims_tmp))
    CALL h5sget_simple_extent_dims_f(dspace_id, tmp_sizes, maxdims, error)
    IF(error>=0)THEN
      ndims=ndims_tmp
      ALLOCATE(dim_sizes(ndims))
      dim_sizes=INT(tmp_sizes,4)
    ELSE
      ndims=-6
    END IF
    DEALLOCATE(tmp_sizes,maxdims)
  END IF
  CALL h5sclose_f(dspace_id, error)
END IF
CALL h5dclose_f(dset_id, error)
END SUBROUTINE hdf5_dset_sizes
!------------------------------------------------------------------------------
!> Get dimensions of a field in a HDF5 file
!!
!! On failure `ndims<0` (-1 if the field or file does not exist) and `dim_sizes` is
!! not allocated
!------------------------------------------------------------------------------
SUBROUTINE hdf5_field_get_sizes(filepath,path,ndims,dim_sizes,handle)
CHARACTER(LEN=*), INTENT(in) :: filepath !< Path to file
CHARACTER(LEN=*), INTENT(in) :: path !< Path of field in file
INTEGER(i4), INTENT(out)  :: ndims !< Number of dimensions in field
INTEGER(i4), ALLOCATABLE, DIMENSION(:), INTENT(out) :: dim_sizes !< Size of each dimension
TYPE(hdf5_file), OPTIONAL, INTENT(in) :: handle !< Open file handle (optional)
INTEGER(i4) :: ntmp(1)
LOGICAL :: ok
TYPE(hdf5_file) :: fh
ndims=-1
IF(.NOT.PRESENT(handle))THEN
  IF(.NOT.oft_file_exist(filepath))RETURN
END IF
DEBUG_STACK_PUSH
CALL hdf5_handle_begin(fh,filepath,'hdf5_field_get_sizes',handle,.FALSE.,ok)
IF(.NOT.ok)ndims=-2
IF(ok.AND.fh%has_id)THEN
  IF(hdf5_path_exists(fh%id,path,hdf5_is_root(fh)))CALL hdf5_dset_sizes(fh%id,path,ndims,dim_sizes)
END IF
!---Share result from root with other ranks
IF(.NOT.fh%local)THEN
  ntmp=ndims
  CALL oft_mpi_bcast(ntmp,1)
  ndims=ntmp(1)
  IF(.NOT.hdf5_is_root(fh))THEN
    IF(ALLOCATED(dim_sizes))DEALLOCATE(dim_sizes)
    IF(ndims>=0)ALLOCATE(dim_sizes(ndims))
  END IF
  IF(ndims>0)CALL oft_mpi_bcast(dim_sizes,ndims)
END IF
CALL hdf5_handle_end(fh,handle)
DEBUG_STACK_POP
END SUBROUTINE hdf5_field_get_sizes
!------------------------------------------------------------------------------
!> Create an empty HDF5 output file
!!
!! Equivalent to \ref oft_io::hdf5_open_file with `create=.TRUE.` followed by
!! \ref oft_io::hdf5_close_file.
!------------------------------------------------------------------------------
SUBROUTINE hdf5_create_file(filename,persistent_space_tracking)
CHARACTER(LEN=*), INTENT(in) :: filename !< Name of file to be created
LOGICAL, OPTIONAL, INTENT(in) :: persistent_space_tracking !< Track free space in file?
TYPE(hdf5_file) :: handle
DEBUG_STACK_PUSH
CALL hdf5_open_file(handle,filename,create=.TRUE.,persistent_space_tracking=persistent_space_tracking)
CALL hdf5_close_file(handle)
DEBUG_STACK_POP
END SUBROUTINE hdf5_create_file
!------------------------------------------------------------------------------
!> Create HDF5 group in existing file
!------------------------------------------------------------------------------
SUBROUTINE hdf5_create_group(filename,group_name,handle)
CHARACTER(LEN=*), INTENT(in) :: filename !< Name of HDF5 file
CHARACTER(LEN=*), INTENT(in) :: group_name !< Group path
TYPE(hdf5_file), OPTIONAL, INTENT(in) :: handle !< Open file handle (optional)
INTEGER(i4) :: error
INTEGER(HID_T) :: grp_id
TYPE(hdf5_file) :: fh
DEBUG_STACK_PUSH
CALL hdf5_handle_begin(fh,filename,'hdf5_create_group',handle,.TRUE.)
IF(fh%has_id)THEN
  CALL h5gcreate_f(fh%id, "/"//TRIM(group_name), grp_id, error)
  IF(error==0)CALL h5gclose_f(grp_id, error)
END IF
CALL hdf5_handle_end(fh,handle)
DEBUG_STACK_POP
END SUBROUTINE hdf5_create_group
!------------------------------------------------------------------------------
!> Delete HDF5 object in existing file
!------------------------------------------------------------------------------
SUBROUTINE hdf5_delete_obj(filename,obj_path,handle)
CHARACTER(LEN=*), INTENT(in) :: filename !< Name of HDF5 file
CHARACTER(LEN=*), INTENT(in) :: obj_path !< Object path
TYPE(hdf5_file), OPTIONAL, INTENT(in) :: handle !< Open file handle (optional)
INTEGER(i4) :: error
TYPE(hdf5_file) :: fh
DEBUG_STACK_PUSH
CALL hdf5_handle_begin(fh,filename,'hdf5_delete_obj',handle,.TRUE.)
IF(fh%has_id)THEN
  CALL h5ldelete_f(fh%id, "/"//TRIM(obj_path), error)
  IF(error/=0)CALL oft_abort('Error deleting object','hdf5_delete_obj',__FILE__)
END IF
CALL hdf5_handle_end(fh,handle)
DEBUG_STACK_POP
END SUBROUTINE hdf5_delete_obj
!------------------------------------------------------------------------------
!> Add string attribute to existing object (group or dataset)
!!
!! Aborts if the object cannot be opened and warns if the attribute cannot be written
!------------------------------------------------------------------------------
SUBROUTINE hdf5_add_string_attribute(filename,objname,aname,attr_data,handle)
CHARACTER(LEN=*), INTENT(in) :: filename !< Name of HDF5 file
CHARACTER(LEN=*), INTENT(in) :: objname !< Name of object (dataset or group)
CHARACTER(LEN=*), INTENT(in) :: aname !< Attribute name
CHARACTER(LEN=80), DIMENSION(:), INTENT(in) :: attr_data !< Attribute data (80-character lines)
TYPE(hdf5_file), OPTIONAL, INTENT(in) :: handle !< Open file handle (optional)
INTEGER(i4) :: error,ierr
INTEGER(i4), PARAMETER :: arank=1
INTEGER(HID_T) :: obj_id,aspace_id,atype_id,attr_id
INTEGER(SIZE_T), PARAMETER :: attrlen=80
INTEGER(HSIZE_T), DIMENSION(1) :: adims
TYPE(hdf5_file) :: fh
DEBUG_STACK_PUSH
CALL hdf5_handle_begin(fh,filename,'hdf5_add_string_attribute',handle,.TRUE.)
error=0
IF(fh%has_id)THEN
  !---Open an existing object
  CALL h5oopen_f(fh%id, objname, obj_id, error)
  IF(error/=0)THEN
    CALL hdf5_handle_end(fh,handle)
    CALL oft_abort('Error opening object','hdf5_add_string_attribute',__FILE__)
  END IF
  !---Create data space and datatype for the attribute, then create attribute and write data
  adims=SIZE(attr_data)
  CALL h5screate_simple_f(arank, adims, aspace_id, error)
  IF(error==0)THEN
    CALL h5tcopy_f(H5T_NATIVE_CHARACTER, atype_id, error)
    IF(error==0)THEN
      CALL h5tset_size_f(atype_id, attrlen, error)
      IF(error==0)THEN
        CALL h5acreate_f(obj_id, aname, atype_id, aspace_id, attr_id, error)
        IF(error==0)THEN
          CALL h5awrite_f(attr_id, atype_id, attr_data, adims, error)
          CALL h5aclose_f(attr_id, ierr)
        END IF
      END IF
      CALL h5tclose_f(atype_id, ierr)
    END IF
    CALL h5sclose_f(aspace_id, ierr)
  END IF
  CALL h5oclose_f(obj_id, ierr)
END IF
CALL hdf5_handle_end(fh,handle)
IF((error/=0).AND.hdf5_is_root(fh))CALL oft_warn('Error writing attribute "'//TRIM(aname)//'" for "' &
  //TRIM(objname)//'" in file '//TRIM(filename))
DEBUG_STACK_POP
END SUBROUTINE hdf5_add_string_attribute
!------------------------------------------------------------------------------
!> Record the build of the Open FUSION Toolkit that wrote a file as attributes of an object
!!
!! Adds string attributes `OFT_VERSION`, `OFT_GIT_HASH`, and `OFT_GIT_DIRTY` (`true`, `false`,
!! or `unknown`) to an existing group or dataset; see \ref oft_base::oft_get_build_info
!------------------------------------------------------------------------------
SUBROUTINE hdf5_write_build_info(filename,objname,handle)
CHARACTER(LEN=*), INTENT(in) :: filename !< Name of HDF5 file
CHARACTER(LEN=*), INTENT(in) :: objname !< Name of object (eg. `/` for the root group)
TYPE(hdf5_file), OPTIONAL, INTENT(in) :: handle !< Open file handle (optional)
CHARACTER(LEN=80) :: version,git_hash,dirty_str
INTEGER(i4) :: git_dirty
DEBUG_STACK_PUSH
CALL oft_get_build_info(version,git_hash,git_dirty)
SELECT CASE(git_dirty)
  CASE(0)
    dirty_str='false'
  CASE(1)
    dirty_str='true'
  CASE DEFAULT
    dirty_str='unknown'
END SELECT
CALL hdf5_add_string_attribute(filename,objname,'OFT_VERSION',[version],handle=handle)
CALL hdf5_add_string_attribute(filename,objname,'OFT_GIT_HASH',[git_hash],handle=handle)
CALL hdf5_add_string_attribute(filename,objname,'OFT_GIT_DIRTY',[dirty_str],handle=handle)
DEBUG_STACK_POP
END SUBROUTINE hdf5_write_build_info
!------------------------------------------------------------------------------
!> String implementation of \ref oft_io::hdf5_write
!------------------------------------------------------------------------------
SUBROUTINE hdf5_write_string(string,filename,path,handle)
CHARACTER(LEN=*), INTENT(in) :: string !< String to write to file
CHARACTER(LEN=*), INTENT(in) :: filename !< Path to file
CHARACTER(LEN=*), INTENT(in) :: path !< Variable path in file
TYPE(hdf5_file), OPTIONAL, INTENT(in) :: handle !< Open file handle (optional)
INTEGER(i4) :: error
INTEGER(HID_T) :: dset_id
INTEGER(HSIZE_T), DIMENSION(1) :: dims
TYPE(hdf5_file) :: fh
DEBUG_STACK_PUSH
CALL hdf5_handle_begin(fh,filename,'hdf5_write_string',handle,.TRUE.)
IF(fh%has_id)THEN
  dims=LEN(string)
  CALL hdf5_dset_create(fh,path,H5T_NATIVE_CHARACTER,dims,dset_id,'hdf5_write_string')
  error=0
  IF(hdf5_is_root(fh))CALL h5dwrite_f(dset_id, H5T_NATIVE_CHARACTER, string, dims, error)
  CALL hdf5_dset_finish_write(fh,path,dset_id,error,'hdf5_write_string')
END IF
CALL hdf5_handle_end(fh,handle)
DEBUG_STACK_POP
END SUBROUTINE hdf5_write_string
!------------------------------------------------------------------------------
!> real(r8) scalar implementation of \ref oft_io::hdf5_write
!------------------------------------------------------------------------------
SUBROUTINE hdf5_write_scalar_r8(val,filename,path,single_prec,handle)
REAL(r8), INTENT(in) :: val !< Value to write to file
CHARACTER(LEN=*), INTENT(in) :: filename !< Path to file
CHARACTER(LEN=*), INTENT(in) :: path !< Variable path in file
LOGICAL, OPTIONAL, INTENT(in) :: single_prec !< Save as single precision?
TYPE(hdf5_file), OPTIONAL, INTENT(in) :: handle !< Open file handle (optional)
REAL(r8) :: tmpval(1)
tmpval(1)=val
CALL hdf5_write_1d_r8(tmpval,filename,path,single_prec,handle)
END SUBROUTINE hdf5_write_scalar_r8
!------------------------------------------------------------------------------
!> logical scalar implementation of \ref oft_io::hdf5_write
!------------------------------------------------------------------------------
SUBROUTINE hdf5_write_scalar_l(val,filename,path,handle)
LOGICAL, INTENT(in) :: val !< Value to write to file
CHARACTER(LEN=*), INTENT(in) :: filename !< Path to file
CHARACTER(LEN=*), INTENT(in) :: path !< Variable path in file
TYPE(hdf5_file), OPTIONAL, INTENT(in) :: handle !< Open file handle (optional)
INTEGER(i4) :: tmpval(1)
DEBUG_STACK_PUSH
IF(val)THEN
  tmpval(1)=1
ELSE
  tmpval(1)=0
END IF
CALL hdf5_write_1d_i4(tmpval,filename,path,handle)
DEBUG_STACK_POP
END SUBROUTINE hdf5_write_scalar_l
!------------------------------------------------------------------------------
!> integer(i4) scalar implementation of \ref oft_io::hdf5_write
!------------------------------------------------------------------------------
SUBROUTINE hdf5_write_scalar_i4(val,filename,path,handle)
INTEGER(i4), INTENT(in) :: val !< Value to write to file
CHARACTER(LEN=*), INTENT(in) :: filename !< Path to file
CHARACTER(LEN=*), INTENT(in) :: path !< Variable path in file
TYPE(hdf5_file), OPTIONAL, INTENT(in) :: handle !< Open file handle (optional)
INTEGER(i4) :: tmpval(1)
DEBUG_STACK_PUSH
tmpval(1)=val
CALL hdf5_write_1d_i4(tmpval,filename,path,handle)
DEBUG_STACK_POP
END SUBROUTINE hdf5_write_scalar_i4
!------------------------------------------------------------------------------
!> integer(i8) scalar implementation of \ref oft_io::hdf5_write
!------------------------------------------------------------------------------
SUBROUTINE hdf5_write_scalar_i8(val,filename,path,handle)
INTEGER(i8), INTENT(in) :: val !< Value to write to file
CHARACTER(LEN=*), INTENT(in) :: filename !< Path to file
CHARACTER(LEN=*), INTENT(in) :: path !< Variable path in file
TYPE(hdf5_file), OPTIONAL, INTENT(in) :: handle !< Open file handle (optional)
INTEGER(i8) :: tmpval(1)
DEBUG_STACK_PUSH
tmpval(1)=val
CALL hdf5_write_1d_i8(tmpval,filename,path,handle)
DEBUG_STACK_POP
END SUBROUTINE hdf5_write_scalar_i8
!------------------------------------------------------------------------------
!> real(r8) 1D array implementation of \ref oft_io::hdf5_write
!------------------------------------------------------------------------------
SUBROUTINE hdf5_write_1d_r8(array,filename,path,single_prec,handle)
REAL(r8), INTENT(in) :: array(:) !< Values to write to file
CHARACTER(LEN=*), INTENT(in) :: filename !< Path to file
CHARACTER(LEN=*), INTENT(in) :: path !< Variable path in file
LOGICAL, OPTIONAL, INTENT(in) :: single_prec !< Save as single precision?
TYPE(hdf5_file), OPTIONAL, INTENT(in) :: handle !< Open file handle (optional)
LOGICAL :: write_single
INTEGER(i4) :: error
INTEGER(HID_T) :: dset_id
INTEGER(HSIZE_T), DIMENSION(1) :: dims
TYPE(hdf5_file) :: fh
DEBUG_STACK_PUSH
!---Write at lower precision?
write_single=.FALSE.
IF(PRESENT(single_prec))write_single=single_prec
CALL hdf5_handle_begin(fh,filename,'hdf5_write_1d_r8',handle,.TRUE.)
IF(fh%has_id)THEN
  dims=SHAPE(array)
  error=0
  IF(write_single)THEN
    CALL hdf5_dset_create(fh,path,H5T_NATIVE_REAL,dims,dset_id,'hdf5_write_1d_r8')
    IF(hdf5_is_root(fh))CALL h5dwrite_f(dset_id, H5T_NATIVE_REAL, REAL(array,4), dims, error)
  ELSE
    CALL hdf5_dset_create(fh,path,H5T_NATIVE_DOUBLE,dims,dset_id,'hdf5_write_1d_r8')
    IF(hdf5_is_root(fh))CALL h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, array, dims, error)
  END IF
  CALL hdf5_dset_finish_write(fh,path,dset_id,error,'hdf5_write_1d_r8')
END IF
CALL hdf5_handle_end(fh,handle)
DEBUG_STACK_POP
END SUBROUTINE hdf5_write_1d_r8
!------------------------------------------------------------------------------
!> integer(i4) 1D array implementation of \ref oft_io::hdf5_write
!------------------------------------------------------------------------------
SUBROUTINE hdf5_write_1d_i4(array,filename,path,handle)
INTEGER(i4), INTENT(in) :: array(:) !< Values to write to file
CHARACTER(LEN=*), INTENT(in) :: filename !< Path to file
CHARACTER(LEN=*), INTENT(in) :: path !< Variable path in file
TYPE(hdf5_file), OPTIONAL, INTENT(in) :: handle !< Open file handle (optional)
INTEGER(i4) :: error
INTEGER(HID_T) :: dset_id
INTEGER(HSIZE_T), DIMENSION(1) :: dims
TYPE(hdf5_file) :: fh
DEBUG_STACK_PUSH
CALL hdf5_handle_begin(fh,filename,'hdf5_write_1d_i4',handle,.TRUE.)
IF(fh%has_id)THEN
  dims=SHAPE(array)
  error=0
  CALL hdf5_dset_create(fh,path,H5T_NATIVE_INTEGER,dims,dset_id,'hdf5_write_1d_i4')
  IF(hdf5_is_root(fh))CALL h5dwrite_f(dset_id, H5T_NATIVE_INTEGER, array, dims, error)
  CALL hdf5_dset_finish_write(fh,path,dset_id,error,'hdf5_write_1d_i4')
END IF
CALL hdf5_handle_end(fh,handle)
DEBUG_STACK_POP
END SUBROUTINE hdf5_write_1d_i4
!------------------------------------------------------------------------------
!> integer(i8) 1D array implementation of \ref oft_io::hdf5_write
!------------------------------------------------------------------------------
SUBROUTINE hdf5_write_1d_i8(array,filename,path,handle)
INTEGER(i8), INTENT(in) :: array(:) !< Values to write to file
CHARACTER(LEN=*), INTENT(in) :: filename !< Path to file
CHARACTER(LEN=*), INTENT(in) :: path !< Variable path in file
TYPE(hdf5_file), OPTIONAL, INTENT(in) :: handle !< Open file handle (optional)
INTEGER(i4) :: error
INTEGER(HID_T) :: dset_id
INTEGER(HSIZE_T), DIMENSION(1) :: dims
TYPE(hdf5_file) :: fh
DEBUG_STACK_PUSH
CALL hdf5_handle_begin(fh,filename,'hdf5_write_1d_i8',handle,.TRUE.)
IF(fh%has_id)THEN
  dims=SHAPE(array)
  error=0
  CALL hdf5_dset_create(fh,path,H5T_STD_I64LE,dims,dset_id,'hdf5_write_1d_i8')
  IF(hdf5_is_root(fh))CALL h5dwrite_f(dset_id, H5T_STD_I64LE, array, dims, error)
  CALL hdf5_dset_finish_write(fh,path,dset_id,error,'hdf5_write_1d_i8')
END IF
CALL hdf5_handle_end(fh,handle)
DEBUG_STACK_POP
END SUBROUTINE hdf5_write_1d_i8
!------------------------------------------------------------------------------
!> real(r8) 2D array implementation of \ref oft_io::hdf5_write
!------------------------------------------------------------------------------
SUBROUTINE hdf5_write_2d_r8(array,filename,path,single_prec,handle)
REAL(r8), INTENT(in) :: array(:,:) !< Values to write to file
CHARACTER(LEN=*), INTENT(in) :: filename !< Path to file
CHARACTER(LEN=*), INTENT(in) :: path !< Variable path in file
LOGICAL, OPTIONAL, INTENT(in) :: single_prec !< Save as single precision?
TYPE(hdf5_file), OPTIONAL, INTENT(in) :: handle !< Open file handle (optional)
LOGICAL :: write_single
INTEGER(i4) :: error
INTEGER(HID_T) :: dset_id
INTEGER(HSIZE_T), DIMENSION(2) :: dims
TYPE(hdf5_file) :: fh
DEBUG_STACK_PUSH
!---Write at lower precision?
write_single=.FALSE.
IF(PRESENT(single_prec))write_single=single_prec
CALL hdf5_handle_begin(fh,filename,'hdf5_write_2d_r8',handle,.TRUE.)
IF(fh%has_id)THEN
  dims=SHAPE(array)
  error=0
  IF(write_single)THEN
    CALL hdf5_dset_create(fh,path,H5T_NATIVE_REAL,dims,dset_id,'hdf5_write_2d_r8')
    IF(hdf5_is_root(fh))CALL h5dwrite_f(dset_id, H5T_NATIVE_REAL, REAL(array,4), dims, error)
  ELSE
    CALL hdf5_dset_create(fh,path,H5T_NATIVE_DOUBLE,dims,dset_id,'hdf5_write_2d_r8')
    IF(hdf5_is_root(fh))CALL h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, array, dims, error)
  END IF
  CALL hdf5_dset_finish_write(fh,path,dset_id,error,'hdf5_write_2d_r8')
END IF
CALL hdf5_handle_end(fh,handle)
DEBUG_STACK_POP
END SUBROUTINE hdf5_write_2d_r8
!------------------------------------------------------------------------------
!> integer(i4) 2D array implementation of \ref oft_io::hdf5_write
!------------------------------------------------------------------------------
SUBROUTINE hdf5_write_2d_i4(array,filename,path,handle)
INTEGER(i4), INTENT(in) :: array(:,:) !< Values to write to file
CHARACTER(LEN=*), INTENT(in) :: filename !< Path to file
CHARACTER(LEN=*), INTENT(in) :: path !< Variable path in file
TYPE(hdf5_file), OPTIONAL, INTENT(in) :: handle !< Open file handle (optional)
INTEGER(i4) :: error
INTEGER(HID_T) :: dset_id
INTEGER(HSIZE_T), DIMENSION(2) :: dims
TYPE(hdf5_file) :: fh
DEBUG_STACK_PUSH
CALL hdf5_handle_begin(fh,filename,'hdf5_write_2d_i4',handle,.TRUE.)
IF(fh%has_id)THEN
  dims=SHAPE(array)
  error=0
  CALL hdf5_dset_create(fh,path,H5T_NATIVE_INTEGER,dims,dset_id,'hdf5_write_2d_i4')
  IF(hdf5_is_root(fh))CALL h5dwrite_f(dset_id, H5T_NATIVE_INTEGER, array, dims, error)
  CALL hdf5_dset_finish_write(fh,path,dset_id,error,'hdf5_write_2d_i4')
END IF
CALL hdf5_handle_end(fh,handle)
DEBUG_STACK_POP
END SUBROUTINE hdf5_write_2d_i4
!------------------------------------------------------------------------------
!> FE vector implementation of \ref oft_io::hdf5_write
!!
!! Collective: must be called by all ranks. If `handle` is present and the data is
!! distributed (`rst_info%full=.FALSE.`), it must be a global handle (`local=.FALSE.`).
!------------------------------------------------------------------------------
SUBROUTINE hdf5_write_rst(rst_info,filename,path,handle)
TYPE(hdf5_rst), INTENT(in) :: rst_info !< Restart data (structure containing data and mapping)
CHARACTER(LEN=*), INTENT(in) :: filename !< Path to file
CHARACTER(LEN=*), INTENT(in) :: path !< Variable path in file
TYPE(hdf5_file), OPTIONAL, INTENT(inout) :: handle !< Open file handle (optional)
INTEGER(i4) :: error
TYPE(hdf5_file) :: fh
DEBUG_STACK_PUSH
IF(oft_debug_print(2))WRITE(*,'(3A)')oft_indent,'Writing FE vector to file: ',TRIM(filename)
IF(PRESENT(handle))THEN
  IF(.NOT.handle%is_open)CALL oft_abort('File handle is not open','hdf5_write_rst',__FILE__)
  CALL hdf5_write_rst_fh(rst_info,path,handle)
ELSE
  !---Wait for any pending operations on file (eg. creation on head task)
  CALL oft_mpi_barrier(error)
  CALL hdf5_open_file(fh,filename,local=.FALSE.)
  CALL hdf5_write_rst_fh(rst_info,path,fh)
  CALL hdf5_close_file(fh)
END IF
DEBUG_STACK_POP
END SUBROUTINE hdf5_write_rst
!------------------------------------------------------------------------------
!> Write FE vector to open file (see \ref oft_io::hdf5_write_rst)
!------------------------------------------------------------------------------
SUBROUTINE hdf5_write_rst_fh(rst_info,path,fh)
TYPE(hdf5_rst), INTENT(in) :: rst_info !< Restart data (structure containing data and mapping)
CHARACTER(LEN=*), INTENT(in) :: path !< Variable path in file
TYPE(hdf5_file), INTENT(inout) :: fh !< Open file handle
INTEGER(i4) :: error
INTEGER(HID_T) :: dset_id
INTEGER(HSIZE_T), DIMENSION(1) :: dims
#ifdef HAVE_PHDF5
INTEGER(i4) :: ierr
INTEGER(HID_T) :: filespace,memspace,plist_id
INTEGER(HSIZE_T), DIMENSION(1) :: count
INTEGER(HSSIZE_T), DIMENSION(1) :: offset
#else
INTEGER(i4) :: i,chunk_count
INTEGER(i8) :: hdr(2)
REAL(r8), ALLOCATABLE, DIMENSION(:) :: chunk
LOGICAL :: ok
#endif
IF(fh%readonly)CALL oft_abort('File opened read-only: '//TRIM(fh%filename),'hdf5_write_rst',__FILE__)
IF((.NOT.rst_info%full).AND.fh%local.AND.(oft_env%nprocs>1))CALL oft_abort( &
  'Distributed write requires a global file handle','hdf5_write_rst',__FILE__)
dims=rst_info%dim
!---Save to file
IF(rst_info%full.OR.(oft_env%nprocs==1))THEN
  IF(fh%has_id)THEN
    CALL hdf5_dset_create(fh,path,H5T_NATIVE_DOUBLE,dims,dset_id,'hdf5_write_rst')
    error=0
    IF(hdf5_is_root(fh))CALL h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, rst_info%data, dims, error)
    CALL hdf5_dset_finish_write(fh,path,dset_id,error,'hdf5_write_rst')
  END IF
ELSE
#ifdef HAVE_PHDF5
  !---Parallel HDF5: all ranks write their chunk with collective MPI-IO
  CALL hdf5_dset_create(fh,path,H5T_NATIVE_DOUBLE,dims,dset_id,'hdf5_write_rst')
  count=rst_info%count
  offset=rst_info%offset
  CALL h5screate_simple_f(1, count, memspace, error)
  IF(error/=0)CALL oft_abort('Error creating memory dataspace','hdf5_write_rst',__FILE__)
  CALL h5dget_space_f(dset_id, filespace, error)
  IF(error/=0)CALL oft_abort('Error getting file dataspace','hdf5_write_rst',__FILE__)
  CALL h5sselect_hyperslab_f(filespace, H5S_SELECT_SET_F, offset, count, error)
  IF(error/=0)CALL oft_abort('Error selecting hyperslab','hdf5_write_rst',__FILE__)
  CALL h5pcreate_f(H5P_DATASET_XFER_F, plist_id, error)
  IF(error==0)CALL h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F, error)
  IF(error/=0)CALL oft_abort('Error creating transfer property list','hdf5_write_rst',__FILE__)
  CALL h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, rst_info%data, count, error, &
                  file_space_id=filespace, mem_space_id=memspace, xfer_prp=plist_id)
  CALL h5sclose_f(filespace, ierr)
  CALL h5sclose_f(memspace, ierr)
  CALL h5pclose_f(plist_id, ierr)
  CALL hdf5_dset_finish_write(fh,path,dset_id,error,'hdf5_write_rst')
#else
#ifdef HAVE_MPI
  !---Serial HDF5: only rank 0 accesses the file (other ranks may not see it yet if it
  !---was just created). Each rank's chunk is sent to rank 0, which writes it.
  IF(hdf5_is_root(fh))THEN
    CALL hdf5_dset_create(fh,path,H5T_NATIVE_DOUBLE,dims,dset_id,'hdf5_write_rst')
    ok=hdf5_slab_rw(dset_id,rst_info%offset,rst_info%count,rst_info%data,.TRUE.)
    DO i=1,oft_env%nprocs-1
      CALL oft_mpi_recv(hdr,2,i,hdf5_chunk_tag)
      chunk_count=INT(hdr(2),4)
      IF(chunk_count>0)THEN
        IF(ALLOCATED(chunk))THEN
          IF(SIZE(chunk)<chunk_count)DEALLOCATE(chunk)
        END IF
        IF(.NOT.ALLOCATED(chunk))ALLOCATE(chunk(chunk_count))
        CALL oft_mpi_recv(chunk,chunk_count,i,hdf5_chunk_tag+1)
        ok=hdf5_slab_rw(dset_id,hdr(1),chunk_count,chunk,.TRUE.).AND.ok
      END IF
    END DO
    IF(ALLOCATED(chunk))DEALLOCATE(chunk)
    error=0
    IF(.NOT.ok)error=-1
    CALL hdf5_dset_finish_write(fh,path,dset_id,error,'hdf5_write_rst')
  ELSE
    hdr=[rst_info%offset,INT(rst_info%count,8)]
    CALL oft_mpi_send(hdr,2,0,hdf5_chunk_tag)
    IF(rst_info%count>0)CALL oft_mpi_send(rst_info%data,rst_info%count,0,hdf5_chunk_tag+1)
  END IF
#else
  CALL oft_abort("Requested distributed write without MPI","hdf5_write_rst",__FILE__)
#endif
#endif
END IF
END SUBROUTINE hdf5_write_rst_fh
!------------------------------------------------------------------------------
!> String implementation of \ref oft_io::hdf5_read
!------------------------------------------------------------------------------
SUBROUTINE hdf5_read_string(string,filename,path,success,handle)
CHARACTER(LEN=:), ALLOCATABLE, INTENT(inout) :: string !< String to read from file
CHARACTER(LEN=*), INTENT(in) :: filename !< Path to file
CHARACTER(LEN=*), INTENT(in) :: path !< Variable path in file
LOGICAL, OPTIONAL, INTENT(out) :: success !< Successful read?
TYPE(hdf5_file), OPTIONAL, INTENT(in) :: handle !< Open file handle (optional)
INTEGER(i4) :: i
CHARACTER(LEN=:), ALLOCATABLE :: strings(:)
IF(ALLOCATED(string))DEALLOCATE(string)
CALL hdf5_read_strings(strings,filename,path,success,handle)
IF(PRESENT(success))THEN
  IF(.NOT.success)RETURN
END IF
IF(.NOT.ALLOCATED(strings))THEN
  IF(PRESENT(success))THEN
    success=.FALSE.
    RETURN
  ELSE
    CALL oft_abort('Error reading string from file: '//TRIM(filename)//' path: '//TRIM(path), &
      'hdf5_read_string',__FILE__)
  END IF
END IF
IF(SIZE(strings)/=1)THEN
  !---Handle strings stored as a character array
  IF(LEN(strings(1))==1)THEN
    ALLOCATE(CHARACTER(LEN=SIZE(strings)) :: string)
    DO i=1,SIZE(strings)
      string(i:i)=strings(i) ! Concatenate single-characters into one string
    END DO
    DEALLOCATE(strings)
    RETURN
  END IF
  IF(PRESENT(success))THEN
    success=.FALSE.
    RETURN
  ELSE
    CALL oft_abort('Error reading string from file: '//TRIM(filename)//' path: '//TRIM(path), &
      'hdf5_read_string',__FILE__)
  END IF
END IF
string = strings(1)
DEALLOCATE(strings)
END SUBROUTINE hdf5_read_string
!------------------------------------------------------------------------------
!> String array implementation of \ref oft_io::hdf5_read
!------------------------------------------------------------------------------
SUBROUTINE hdf5_read_strings(strings,filename,path,success,handle)
CHARACTER(LEN=:), ALLOCATABLE, INTENT(inout) :: strings(:) !< Strings to read from file
CHARACTER(LEN=*), INTENT(in) :: filename !< Path to file
CHARACTER(LEN=*), INTENT(in) :: path !< Variable path in file
LOGICAL, OPTIONAL, INTENT(out) :: success !< Successful read?
TYPE(hdf5_file), OPTIONAL, INTENT(in) :: handle !< Open file handle (optional)
INTEGER(i4) :: error,ierr
INTEGER(HSIZE_T) :: space_count,string_size
INTEGER(HID_T) :: dset_id,dspace_id,type_id
INTEGER(HSIZE_T), DIMENSION(1) :: dims
INTEGER(i8) :: sizes(2)
LOGICAL :: ok
TYPE(hdf5_file) :: fh
TYPE(hdf5_err_state) :: err_state
IF(PRESENT(success))success=.FALSE.
CALL hdf5_handle_begin(fh,filename,'hdf5_read_strings',handle,.FALSE.,ok)
IF(ok.AND.fh%has_id)THEN
  CALL hdf5_quiet_begin(err_state,PRESENT(success))
  ok=.FALSE.
  CALL h5dopen_f(fh%id, "/"//TRIM(path), dset_id, error)
  IF(error==0)THEN
    !---Get string size and number of strings
    CALL h5dget_type_f(dset_id, type_id, error)
    IF(error==0)THEN
      CALL h5tget_size_f(type_id, string_size, error)
      IF(error==0)THEN
        CALL h5dget_space_f(dset_id, dspace_id, error)
        IF(error==0)THEN
          CALL h5sget_simple_extent_npoints_f(dspace_id, space_count, error)
          IF(error==0)THEN
            ok=.TRUE.
            !---Read data on root
            IF(hdf5_is_root(fh))THEN
              dims=space_count
              IF(ALLOCATED(strings))DEALLOCATE(strings)
              ALLOCATE(CHARACTER(LEN=string_size) :: strings(dims(1)))
              CALL h5dread_f(dset_id, type_id, strings, dims, error)
              ok=(error==0)
              IF(.NOT.ok)DEALLOCATE(strings)
            END IF
          END IF
          CALL h5sclose_f(dspace_id, ierr)
        END IF
      END IF
      CALL h5tclose_f(type_id, ierr)
    END IF
    CALL h5dclose_f(dset_id, ierr)
  END IF
  CALL hdf5_quiet_end(err_state)
END IF
!---Share result from root with other ranks
IF(.NOT.fh%local)THEN
  CALL oft_mpi_bcast(ok)
  IF(ok)THEN
    IF(hdf5_is_root(fh))sizes=[INT(LEN(strings),8),INT(SIZE(strings),8)]
    CALL oft_mpi_bcast(sizes,2)
    IF(.NOT.hdf5_is_root(fh))THEN
      IF(ALLOCATED(strings))DEALLOCATE(strings)
      ALLOCATE(CHARACTER(LEN=sizes(1)) :: strings(sizes(2)))
    END IF
    CALL oft_mpi_bcast(strings,INT(sizes(2),4))
  END IF
END IF
CALL hdf5_handle_end(fh,handle)
IF(PRESENT(success))success=ok
END SUBROUTINE hdf5_read_strings
!------------------------------------------------------------------------------
!> real(r8) scalar implementation of \ref oft_io::hdf5_read
!------------------------------------------------------------------------------
SUBROUTINE hdf5_read_scalar_r8(val,filename,path,success,handle)
REAL(r8), INTENT(out) :: val !< Value to read from file
CHARACTER(LEN=*), INTENT(in) :: filename !< Path to file
CHARACTER(LEN=*), INTENT(in) :: path !< Variable path in file
LOGICAL, OPTIONAL, INTENT(out) :: success !< Successful read?
TYPE(hdf5_file), OPTIONAL, INTENT(in) :: handle !< Open file handle (optional)
REAL(r8) :: tmpval(1)
CALL hdf5_read_1d_r8(tmpval,filename,path,success,handle)
val=tmpval(1)
END SUBROUTINE hdf5_read_scalar_r8
!------------------------------------------------------------------------------
!> logical scalar implementation of \ref oft_io::hdf5_read
!------------------------------------------------------------------------------
SUBROUTINE hdf5_read_scalar_l(val,filename,path,success,handle)
LOGICAL, INTENT(out) :: val !< Value to read from file
CHARACTER(LEN=*), INTENT(in) :: filename !< Path to file
CHARACTER(LEN=*), INTENT(in) :: path !< Variable path in file
LOGICAL, OPTIONAL, INTENT(out) :: success !< Successful read?
TYPE(hdf5_file), OPTIONAL, INTENT(in) :: handle !< Open file handle (optional)
LOGICAL :: success_read
INTEGER(i4) :: tmpval(1)
CALL hdf5_read_1d_i4(tmpval,filename,path,success_read,handle)
IF(.NOT.success_read)THEN
  val=.FALSE.
  IF(PRESENT(success))success=.FALSE.
  RETURN
END IF
IF(tmpval(1)==0)THEN
  val=.FALSE.
ELSE IF(tmpval(1)==1)THEN
  val=.TRUE.
ELSE
  val=.FALSE.
  IF(PRESENT(success))success=.FALSE.
  RETURN
END IF
IF(PRESENT(success))success=.TRUE.
END SUBROUTINE hdf5_read_scalar_l
!------------------------------------------------------------------------------
!> integer(i4) scalar implementation of \ref oft_io::hdf5_read
!------------------------------------------------------------------------------
SUBROUTINE hdf5_read_scalar_i4(val,filename,path,success,handle)
INTEGER(i4), INTENT(out) :: val !< Value to read from file
CHARACTER(LEN=*), INTENT(in) :: filename !< Path to file
CHARACTER(LEN=*), INTENT(in) :: path !< Variable path in file
LOGICAL, OPTIONAL, INTENT(out) :: success !< Successful read?
TYPE(hdf5_file), OPTIONAL, INTENT(in) :: handle !< Open file handle (optional)
INTEGER(i4) :: tmpval(1)
CALL hdf5_read_1d_i4(tmpval,filename,path,success,handle)
val=tmpval(1)
END SUBROUTINE hdf5_read_scalar_i4
!------------------------------------------------------------------------------
!> real(r8) 1D array implementation of \ref oft_io::hdf5_read
!------------------------------------------------------------------------------
SUBROUTINE hdf5_read_1d_r8(array,filename,path,success,handle)
REAL(r8), INTENT(inout) :: array(:) !< Values to read from file
CHARACTER(LEN=*), INTENT(in) :: filename !< Path to file
CHARACTER(LEN=*), INTENT(in) :: path !< Variable path in file
LOGICAL, OPTIONAL, INTENT(out) :: success !< Successful read?
TYPE(hdf5_file), OPTIONAL, INTENT(in) :: handle !< Open file handle (optional)
INTEGER(i4) :: error,ierr
INTEGER(HID_T) :: dset_id
INTEGER(HSIZE_T), DIMENSION(1) :: dims
LOGICAL :: ok
TYPE(hdf5_file) :: fh
TYPE(hdf5_err_state) :: err_state
IF(PRESENT(success))success=.FALSE.
CALL hdf5_handle_begin(fh,filename,'hdf5_read_1d_r8',handle,.FALSE.,ok)
IF(ok.AND.fh%has_id)THEN
  CALL hdf5_quiet_begin(err_state,PRESENT(success))
  CALL h5dopen_f(fh%id, "/"//TRIM(path), dset_id, error)
  ok=(error==0)
  IF(ok)THEN
    !---Read data on root
    IF(hdf5_is_root(fh))THEN
      dims=SHAPE(array)
      CALL h5dread_f(dset_id, H5T_NATIVE_DOUBLE, array, dims, error)
      ok=(error==0)
    END IF
    CALL h5dclose_f(dset_id, ierr)
  END IF
  CALL hdf5_quiet_end(err_state)
END IF
!---Share result from root with other ranks
IF(.NOT.fh%local)THEN
  CALL oft_mpi_bcast(ok)
  IF(ok)CALL oft_mpi_bcast(array,SIZE(array))
END IF
CALL hdf5_handle_end(fh,handle)
IF(PRESENT(success))success=ok
END SUBROUTINE hdf5_read_1d_r8
!------------------------------------------------------------------------------
!> integer(i4) 1D array implementation of \ref oft_io::hdf5_read
!------------------------------------------------------------------------------
SUBROUTINE hdf5_read_1d_i4(array,filename,path,success,handle)
INTEGER(i4), INTENT(inout) :: array(:) !< Values to read from file
CHARACTER(LEN=*), INTENT(in) :: filename !< Path to file
CHARACTER(LEN=*), INTENT(in) :: path !< Variable path in file
LOGICAL, OPTIONAL, INTENT(out) :: success !< Successful read?
TYPE(hdf5_file), OPTIONAL, INTENT(in) :: handle !< Open file handle (optional)
INTEGER(i4) :: error,ierr
INTEGER(HID_T) :: dset_id
INTEGER(HSIZE_T), DIMENSION(1) :: dims
LOGICAL :: ok
TYPE(hdf5_file) :: fh
TYPE(hdf5_err_state) :: err_state
IF(PRESENT(success))success=.FALSE.
CALL hdf5_handle_begin(fh,filename,'hdf5_read_1d_i4',handle,.FALSE.,ok)
IF(ok.AND.fh%has_id)THEN
  CALL hdf5_quiet_begin(err_state,PRESENT(success))
  CALL h5dopen_f(fh%id, "/"//TRIM(path), dset_id, error)
  ok=(error==0)
  IF(ok)THEN
    !---Read data on root
    IF(hdf5_is_root(fh))THEN
      dims=SHAPE(array)
      CALL h5dread_f(dset_id, H5T_NATIVE_INTEGER, array, dims, error)
      ok=(error==0)
    END IF
    CALL h5dclose_f(dset_id, ierr)
  END IF
  CALL hdf5_quiet_end(err_state)
END IF
!---Share result from root with other ranks
IF(.NOT.fh%local)THEN
  CALL oft_mpi_bcast(ok)
  IF(ok)CALL oft_mpi_bcast(array,SIZE(array))
END IF
CALL hdf5_handle_end(fh,handle)
IF(PRESENT(success))success=ok
END SUBROUTINE hdf5_read_1d_i4
!------------------------------------------------------------------------------
!> real(r8) 2D array implementation of \ref oft_io::hdf5_read
!------------------------------------------------------------------------------
SUBROUTINE hdf5_read_2d_r8(array,filename,path,success,handle)
REAL(r8), INTENT(inout) :: array(:,:) !< Values to read from file
CHARACTER(LEN=*), INTENT(in) :: filename !< Path to file
CHARACTER(LEN=*), INTENT(in) :: path !< Variable path in file
LOGICAL, OPTIONAL, INTENT(out) :: success !< Successful read?
TYPE(hdf5_file), OPTIONAL, INTENT(in) :: handle !< Open file handle (optional)
INTEGER(i4) :: error,ierr
INTEGER(HID_T) :: dset_id
INTEGER(HSIZE_T), DIMENSION(2) :: dims
REAL(r8), ALLOCATABLE, DIMENSION(:) :: tmp
LOGICAL :: ok
TYPE(hdf5_file) :: fh
TYPE(hdf5_err_state) :: err_state
IF(PRESENT(success))success=.FALSE.
CALL hdf5_handle_begin(fh,filename,'hdf5_read_2d_r8',handle,.FALSE.,ok)
IF(ok.AND.fh%has_id)THEN
  CALL hdf5_quiet_begin(err_state,PRESENT(success))
  CALL h5dopen_f(fh%id, "/"//TRIM(path), dset_id, error)
  ok=(error==0)
  IF(ok)THEN
    !---Read data on root
    IF(hdf5_is_root(fh))THEN
      dims=SHAPE(array)
      CALL h5dread_f(dset_id, H5T_NATIVE_DOUBLE, array, dims, error)
      ok=(error==0)
    END IF
    CALL h5dclose_f(dset_id, ierr)
  END IF
  CALL hdf5_quiet_end(err_state)
END IF
!---Share result from root with other ranks
IF(.NOT.fh%local)THEN
  CALL oft_mpi_bcast(ok)
  IF(ok)THEN
    ALLOCATE(tmp(SIZE(array)))
    IF(hdf5_is_root(fh))tmp=RESHAPE(array,[SIZE(array)])
    CALL oft_mpi_bcast(tmp,SIZE(tmp))
    array=RESHAPE(tmp,SHAPE(array))
    DEALLOCATE(tmp)
  END IF
END IF
CALL hdf5_handle_end(fh,handle)
IF(PRESENT(success))success=ok
END SUBROUTINE hdf5_read_2d_r8
!------------------------------------------------------------------------------
!> integer(i4) 2D array implementation of \ref oft_io::hdf5_read
!------------------------------------------------------------------------------
SUBROUTINE hdf5_read_2d_i4(array,filename,path,success,handle)
INTEGER(i4), INTENT(inout) :: array(:,:) !< Values to read from file
CHARACTER(LEN=*), INTENT(in) :: filename !< Path to file
CHARACTER(LEN=*), INTENT(in) :: path !< Variable path in file
LOGICAL, OPTIONAL, INTENT(out) :: success !< Successful read?
TYPE(hdf5_file), OPTIONAL, INTENT(in) :: handle !< Open file handle (optional)
INTEGER(i4) :: error,ierr
INTEGER(HID_T) :: dset_id
INTEGER(HSIZE_T), DIMENSION(2) :: dims
INTEGER(i4), ALLOCATABLE, DIMENSION(:) :: tmp
LOGICAL :: ok
TYPE(hdf5_file) :: fh
TYPE(hdf5_err_state) :: err_state
IF(PRESENT(success))success=.FALSE.
CALL hdf5_handle_begin(fh,filename,'hdf5_read_2d_i4',handle,.FALSE.,ok)
IF(ok.AND.fh%has_id)THEN
  CALL hdf5_quiet_begin(err_state,PRESENT(success))
  CALL h5dopen_f(fh%id, "/"//TRIM(path), dset_id, error)
  ok=(error==0)
  IF(ok)THEN
    !---Read data on root
    IF(hdf5_is_root(fh))THEN
      dims=SHAPE(array)
      CALL h5dread_f(dset_id, H5T_NATIVE_INTEGER, array, dims, error)
      ok=(error==0)
    END IF
    CALL h5dclose_f(dset_id, ierr)
  END IF
  CALL hdf5_quiet_end(err_state)
END IF
!---Share result from root with other ranks
IF(.NOT.fh%local)THEN
  CALL oft_mpi_bcast(ok)
  IF(ok)THEN
    ALLOCATE(tmp(SIZE(array)))
    IF(hdf5_is_root(fh))tmp=RESHAPE(array,[SIZE(array)])
    CALL oft_mpi_bcast(tmp,SIZE(tmp))
    array=RESHAPE(tmp,SHAPE(array))
    DEALLOCATE(tmp)
  END IF
END IF
CALL hdf5_handle_end(fh,handle)
IF(PRESENT(success))success=ok
END SUBROUTINE hdf5_read_2d_i4
!------------------------------------------------------------------------------
!> FE vector implementation of \ref oft_io::hdf5_read
!!
!! Collective: must be called by all ranks. If `handle` is present and the data is
!! distributed (`rst_info%full=.FALSE.`), it must be a global handle (`local=.FALSE.`).
!------------------------------------------------------------------------------
SUBROUTINE hdf5_read_rst(rst_info,filename,path,success,handle)
TYPE(hdf5_rst), INTENT(inout) :: rst_info !< Restart data (structure containing mapping and data holder)
CHARACTER(LEN=*), INTENT(in) :: filename !< Path to file
CHARACTER(LEN=*), INTENT(in) :: path !< Variable path in file
LOGICAL, OPTIONAL, INTENT(out) :: success !< Successful read?
TYPE(hdf5_file), OPTIONAL, INTENT(inout) :: handle !< Open file handle (optional)
INTEGER(i4) :: error
LOGICAL :: ok
TYPE(hdf5_file) :: fh
IF(PRESENT(success))success=.FALSE.
IF(oft_debug_print(2))WRITE(*,'(2X,2A)')'Reading field from restart file: ',TRIM(filename)
IF(PRESENT(handle))THEN
  IF(.NOT.handle%is_open)CALL oft_abort('File handle is not open','hdf5_read_rst',__FILE__)
  ok=hdf5_read_rst_fh(rst_info,path,handle,PRESENT(success))
ELSE
  CALL oft_mpi_barrier(error)
  CALL hdf5_open_file(fh,filename,readonly=.TRUE.,local=.FALSE.,success=ok)
  IF(.NOT.ok)THEN
    IF(PRESENT(success))RETURN
    CALL oft_abort('Error opening file: '//TRIM(filename),'hdf5_read_rst',__FILE__)
  END IF
  ok=hdf5_read_rst_fh(rst_info,path,fh,PRESENT(success))
  CALL hdf5_close_file(fh)
END IF
IF(PRESENT(success))success=ok
END SUBROUTINE hdf5_read_rst
!------------------------------------------------------------------------------
!> Read FE vector from open file (see \ref oft_io::hdf5_read_rst)
!!
!! @result Was data read successfully? (abort on failure unless `quiet`)
!------------------------------------------------------------------------------
FUNCTION hdf5_read_rst_fh(rst_info,path,fh,quiet) RESULT(ok)
TYPE(hdf5_rst), INTENT(inout) :: rst_info !< Restart data (structure containing mapping and data holder)
CHARACTER(LEN=*), INTENT(in) :: path !< Variable path in file
TYPE(hdf5_file), INTENT(inout) :: fh !< Open file handle
LOGICAL, INTENT(in) :: quiet !< Return on failure (without printing HDF5 errors) instead of aborting
LOGICAL :: ok
INTEGER(i4) :: error,ierr
INTEGER(HID_T) :: dset_id
INTEGER(HSIZE_T), DIMENSION(1) :: count
CHARACTER(LEN=40) :: err_msg
TYPE(hdf5_err_state) :: err_state
#ifdef HAVE_PHDF5
INTEGER(HID_T) :: filespace,memspace,plist_id
INTEGER(HSSIZE_T), DIMENSION(1) :: offset
LOGICAL :: opened
#else
INTEGER(i4) :: i,chunk_count
INTEGER(i8) :: hdr(2)
REAL(r8), ALLOCATABLE, DIMENSION(:) :: chunk
#endif
IF((.NOT.rst_info%full).AND.fh%local.AND.(oft_env%nprocs>1))CALL oft_abort( &
  'Distributed read requires a global file handle','hdf5_read_rst',__FILE__)
ok=.TRUE.
err_msg='Error reading dataset'
count=rst_info%count
IF(fh%has_id)CALL hdf5_quiet_begin(err_state,quiet)
IF(rst_info%full.OR.(oft_env%nprocs==1))THEN
  !---Open dataset on all ranks with the file open, read full dataset on root
  IF(fh%has_id)THEN
    ok=hdf5_rst_dset_open(fh%id,path,rst_info%dim,dset_id,err_msg)
    IF(ok)THEN
      IF(hdf5_is_root(fh))THEN
        CALL h5dread_f(dset_id, H5T_NATIVE_DOUBLE, rst_info%data, count, error)
        ok=(error==0)
      END IF
      CALL h5dclose_f(dset_id, ierr)
    END IF
  END IF
  !---Share result from root with other ranks
  IF(.NOT.fh%local)THEN
    CALL oft_mpi_bcast(ok)
    IF(ok)CALL oft_mpi_bcast(rst_info%data,rst_info%count)
  END IF
ELSE
#ifdef HAVE_PHDF5
  !---Parallel HDF5: all ranks read their chunk with collective MPI-IO
  ok=hdf5_rst_dset_open(fh%id,path,rst_info%dim,dset_id,err_msg)
  opened=ok
  memspace=-1
  filespace=-1
  plist_id=-1
  IF(ok)THEN
    offset=rst_info%offset
    CALL h5screate_simple_f(1, count, memspace, error)
    IF(error/=0)memspace=-1
    IF(error==0)CALL h5dget_space_f(dset_id, filespace, error)
    IF(error/=0)filespace=-1
    IF(error==0)CALL h5sselect_hyperslab_f(filespace, H5S_SELECT_SET_F, offset, count, error)
    IF(error==0)CALL h5pcreate_f(H5P_DATASET_XFER_F, plist_id, error)
    IF(error/=0)plist_id=-1
    IF(error==0)CALL h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F, error)
    IF(error/=0)err_msg='Error setting up dataset read'
    ok=(error==0)
  END IF
  !---Only start the collective read if every rank is ready
  ok=oft_mpi_and(ok)
  IF(ok)THEN
    CALL h5dread_f(dset_id, H5T_NATIVE_DOUBLE, rst_info%data, count, error, &
      file_space_id=filespace, mem_space_id=memspace, xfer_prp=plist_id)
    ok=(error==0)
  END IF
  IF(plist_id/=-1)CALL h5pclose_f(plist_id, ierr)
  IF(filespace/=-1)CALL h5sclose_f(filespace, ierr)
  IF(memspace/=-1)CALL h5sclose_f(memspace, ierr)
  IF(opened)CALL h5dclose_f(dset_id, ierr)
#else
#ifdef HAVE_MPI
  !---Serial HDF5: only rank 0 accesses the file. Rank 0 reads each rank's chunk and sends it.
  IF(hdf5_is_root(fh))ok=hdf5_rst_dset_open(fh%id,path,rst_info%dim,dset_id,err_msg)
  CALL oft_mpi_bcast(ok)
  IF(ok)THEN
    IF(hdf5_is_root(fh))THEN
      ok=hdf5_slab_rw(dset_id,rst_info%offset,rst_info%count,rst_info%data,.FALSE.)
      DO i=1,oft_env%nprocs-1
        CALL oft_mpi_recv(hdr,2,i,hdf5_chunk_tag)
        chunk_count=INT(hdr(2),4)
        IF(chunk_count>0)THEN
          IF(ALLOCATED(chunk))THEN
            IF(SIZE(chunk)<chunk_count)DEALLOCATE(chunk)
          END IF
          IF(.NOT.ALLOCATED(chunk))ALLOCATE(chunk(chunk_count))
          ok=hdf5_slab_rw(dset_id,hdr(1),chunk_count,chunk,.FALSE.).AND.ok
          CALL oft_mpi_send(chunk,chunk_count,i,hdf5_chunk_tag+1) ! Always send so receiver does not hang
        END IF
      END DO
      IF(ALLOCATED(chunk))DEALLOCATE(chunk)
      CALL h5dclose_f(dset_id, ierr)
    ELSE
      hdr=[rst_info%offset,INT(rst_info%count,8)]
      CALL oft_mpi_send(hdr,2,0,hdf5_chunk_tag)
      IF(rst_info%count>0)CALL oft_mpi_recv(rst_info%data,rst_info%count,0,hdf5_chunk_tag+1)
    END IF
  END IF
#else
  ok=.FALSE.
  err_msg='Distributed read without MPI'
#endif
#endif
  ok=oft_mpi_and(ok)
END IF
IF(fh%has_id)CALL hdf5_quiet_end(err_state)
IF((.NOT.ok).AND.(.NOT.quiet))CALL oft_abort(TRIM(err_msg)//' "'//TRIM(path)//'" in file ' &
  //TRIM(fh%filename),'hdf5_read_rst',__FILE__)
END FUNCTION hdf5_read_rst_fh
!------------------------------------------------------------------------------
!> Open dataset for FE vector and check its size
!!
!! @result Was dataset opened successfully? (dataset is closed on failure)
!------------------------------------------------------------------------------
FUNCTION hdf5_rst_dset_open(file_id,path,dim,dset_id,err_msg) RESULT(ok)
INTEGER(HID_T), INTENT(in) :: file_id !< Open HDF5 file
CHARACTER(LEN=*), INTENT(in) :: path !< Variable path in file
INTEGER(i8), INTENT(in) :: dim !< Expected size of dataset
INTEGER(HID_T), INTENT(out) :: dset_id !< Dataset identifier
CHARACTER(LEN=*), INTENT(inout) :: err_msg !< Error message
LOGICAL :: ok
INTEGER(i4) :: error,ierr
INTEGER(HID_T) :: dspace_id
INTEGER(HSIZE_T) :: space_count
CALL h5dopen_f(file_id, "/"//TRIM(path), dset_id, error)
IF(error/=0)THEN
  err_msg='Error opening dataset'
  ok=.FALSE.
  RETURN
END IF
!---Check size
CALL h5dget_space_f(dset_id, dspace_id, error)
IF(error==0)THEN
  CALL h5sget_simple_extent_npoints_f(dspace_id, space_count, error)
  CALL h5sclose_f(dspace_id, ierr)
END IF
ok=(error==0)
IF(.NOT.ok)THEN
  err_msg='Could not read dataset size'
ELSE IF(space_count/=dim)THEN
  err_msg='Dataset size does not match'
  ok=.FALSE.
END IF
IF(.NOT.ok)CALL h5dclose_f(dset_id, ierr)
END FUNCTION hdf5_rst_dset_open
!------------------------------------------------------------------------------
!> Write or read a contiguous chunk of a 1D dataset (independent I/O)
!!
!! @result Was the operation successful?
!------------------------------------------------------------------------------
FUNCTION hdf5_slab_rw(dset_id,offset,count,data,write) RESULT(ok)
INTEGER(HID_T), INTENT(in) :: dset_id !< Open dataset
INTEGER(i8), INTENT(in) :: offset !< Offset of chunk in dataset
INTEGER(i4), INTENT(in) :: count !< Size of chunk
REAL(r8), INTENT(inout) :: data(:) !< Chunk data (at least `count` values)
LOGICAL, INTENT(in) :: write !< Write (`.TRUE.`) or read (`.FALSE.`)?
LOGICAL :: ok
INTEGER(i4) :: error,ierr
INTEGER(HID_T) :: filespace,memspace
INTEGER(HSIZE_T), DIMENSION(1) :: cnt
INTEGER(HSSIZE_T), DIMENSION(1) :: off
ok=.TRUE.
IF(count<=0)RETURN
ok=.FALSE.
cnt=count
off=offset
CALL h5screate_simple_f(1, cnt, memspace, error)
IF(error/=0)RETURN
CALL h5dget_space_f(dset_id, filespace, error)
IF(error==0)THEN
  CALL h5sselect_hyperslab_f(filespace, H5S_SELECT_SET_F, off, cnt, error)
  IF(error==0)THEN
    IF(write)THEN
      CALL h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, data, cnt, error, &
        file_space_id=filespace, mem_space_id=memspace)
    ELSE
      CALL h5dread_f(dset_id, H5T_NATIVE_DOUBLE, data, cnt, error, &
        file_space_id=filespace, mem_space_id=memspace)
    END IF
    ok=(error==0)
  END IF
  CALL h5sclose_f(filespace, ierr)
END IF
CALL h5sclose_f(memspace, ierr)
END FUNCTION hdf5_slab_rw
!------------------------------------------------------------------------------
!> Deallocate internal storage fields created for HDF5 collective I/O
!------------------------------------------------------------------------------
SUBROUTINE hdf5_rst_destroy(self)
TYPE(hdf5_rst), INTENT(inout) :: self
IF(ASSOCIATED(self%data))DEALLOCATE(self%data)
END SUBROUTINE hdf5_rst_destroy
END MODULE oft_io
