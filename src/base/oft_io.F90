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
type :: hdf5_rst
  logical :: full = .TRUE. !< Distributed data flag
  integer(i4) :: count = 0 !< Number of values owned by local process
  integer(i8) :: offset = 0 !< Offset in global array
  integer(i8) :: dim = 0 !< Length of global array
  real(r8), pointer, dimension(:) :: data => NULL() !< Array holding local data
end type hdf5_rst
!------------------------------------------------------------------------------
!> Handle to an open HDF5 file
!!
!! Opened with \ref oft_io::hdf5_open_file and closed with \ref oft_io::hdf5_close_file.
!! Passing a handle (`handle=` argument) to \ref oft_io::hdf5_write, \ref oft_io::hdf5_read,
!! \ref oft_io::hdf5_field_exist and related routines performs the operation on the already
!! open file, instead of opening and closing the file for every call. This reduces the number
!! of file-system metadata operations, which can be slow on large parallel file systems.
!!
!! Handles opened with `parallel=.TRUE.` are collective: every rank in `oft_env%comm` must
!! open the handle, make the same sequence of calls using it, and close it. In this mode
!! non-distributed data is written by rank 0 only, and read by rank 0 and broadcast to all
!! other ranks. When built with parallel HDF5 the file is opened on all ranks with the MPI-IO
!! driver. Otherwise the file is only ever opened on rank 0 and distributed data is sent to
!! (or from) rank 0 over MPI, so other ranks never access the file (and never need to see a
!! file just created on another node).
!------------------------------------------------------------------------------
type :: hdf5_file
  integer(HID_T) :: id = -1 !< HDF5 file identifier (only valid if `has_id`)
  logical :: is_open = .FALSE. !< Is the handle open?
  logical :: parallel = .FALSE. !< Handle shared by all ranks (collective)?
  logical :: mpio = .FALSE. !< File opened on all ranks with the MPI-IO driver?
  logical :: has_id = .FALSE. !< Is the file open on this rank?
  logical :: readonly = .FALSE. !< File opened read-only?
  character(LEN=OFT_PATH_SLEN) :: filename = '' !< Name of file
end type hdf5_file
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
integer(i4) :: hdf5_fcount=0 !< Number of HDF5 fields
integer(i4) :: hdf5_ts=0 !< Number of HDF5 time steps
integer(i4), parameter :: hdf5_nl=800 !< Maximum number of HDF5 fields
integer(i4), parameter :: hdf5_flen=40 !< Maximum size of HDF5 filenames
integer(i4), private :: hdf5_lib_count=0 !< Reference count for HDF5 Fortran interface
!---Internal helpers
PRIVATE hdf5_bcast_l, hdf5_bcast_i4, hdf5_bcast_i8, hdf5_bcast_r8, hdf5_bcast_chars, &
  hdf5_handle_begin, hdf5_handle_end, hdf5_remove_existing, hdf5_path_exists, hdf5_dset_sizes, &
  hdf5_write_rst_fh, hdf5_read_rst_fh, hdf5_rst_dset_open, hdf5_slab_rw, hdf5_chunk_send_hdr, &
  hdf5_chunk_recv_hdr, hdf5_chunk_send_data, hdf5_chunk_recv_data
integer(i4), private, parameter :: hdf5_chunk_tag=7140 !< MPI tag for serial HDF5 chunk transfers
#ifdef HAVE_PHDF5
PRIVATE hdf5_mpio_fapl
#endif
contains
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
CALL hdf5_create_file(TRIM(self%file_path),persistent_space_tracking)
CALL hdf5_create_group(TRIM(self%file_path),TRIM(self%group_name))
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
IF(.NOT.oft_file_exist(TRIM(self%file_path)))CALL oft_abort("File does not exist", &
  "xdmf_add_mesh",__FILE__)
hdf5_path=TRIM(self%group_name)//"/"//TRIM(self%grid_names(self%n_grids))
CALL hdf5_create_group(TRIM(self%file_path),TRIM(hdf5_path))
CALL hdf5_write(mesh_type,TRIM(self%file_path),TRIM(hdf5_path)//"/TYPE")
CALL hdf5_write(pt_list,TRIM(self%file_path),TRIM(hdf5_path)//"/R",single_prec=.TRUE.)
CALL hdf5_write(cell_list,TRIM(self%file_path),TRIM(hdf5_path)//"/LC")
#ifdef HAVE_MPI
CALL hdf5_write(oft_env%nprocs,TRIM(self%file_path),TRIM(hdf5_path)//"/NBLOCKS")
#endif
!---Create static storage
CALL hdf5_create_group(TRIM(self%file_path),TRIM(hdf5_path)//"/"//hdf5_ts_str(0))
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
DEBUG_STACK_PUSH
if(oft_debug_print(1))write(*,'(2A,ES11.4)')oft_indent,'Creating plot time: ',t
IF(.NOT.oft_file_exist(TRIM(self%file_path)))CALL oft_abort("File does not exist", &
  "xdmf_add_timestep",__FILE__)
self%n_ts=self%n_ts+1
DO i=1,self%n_grids
  hdf5_path=TRIM(self%group_name)//"/"//TRIM(self%grid_names(i))//"/"//TRIM(hdf5_ts_str(self%n_ts))
  CALL hdf5_create_group(TRIM(self%file_path),TRIM(hdf5_path))
  CALL hdf5_write(t,TRIM(self%file_path),TRIM(hdf5_path)//"/TIME")
END DO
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
DEBUG_STACK_PUSH
istart=1
IF(PRESENT(clear_static))THEN
  IF(clear_static)istart=0
END IF
if(oft_debug_print(1))write(*,'(2A,I6,A)')oft_indent,'Clearing ',self%n_ts+(1-istart),' existing timesteps'
IF(.NOT.oft_file_exist(TRIM(self%file_path)))CALL oft_abort("File does not exist", &
  "xdmf_clear_timesteps",__FILE__)
DO i=istart,self%n_ts
  DO j=1,self%n_grids
    hdf5_path=TRIM(self%group_name)//"/"//TRIM(self%grid_names(j))//"/"//TRIM(hdf5_ts_str(i))
    CALL hdf5_delete_obj(TRIM(self%file_path),TRIM(hdf5_path))
  END DO
END DO
self%n_ts=0
IF(istart==0)THEN
  DO j=1,self%n_grids
    hdf5_path=TRIM(self%group_name)//"/"//TRIM(self%grid_names(j))
    CALL hdf5_create_group(TRIM(self%file_path),TRIM(hdf5_path)//"/"//hdf5_ts_str(0))
  END DO
END IF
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
CHARACTER(LEN=80) :: attr_data
IF(.NOT.oft_file_exist(TRIM(self%file_path)))CALL oft_abort("File does not exist", &
  "xdmf_write_scalar",__FILE__)
grid_lower = TRIM(grid_name)
CALL string_to_lower(grid_lower)
hdf5_path=TRIM(self%group_name)//"/"//TRIM(grid_lower)//"/"//TRIM(hdf5_ts_str(self%n_ts))
IF(.NOT.hdf5_field_exist(TRIM(self%file_path),TRIM(hdf5_path)))CALL oft_abort("Timestep does not exist", &
  "xdmf_write_scalar",__FILE__)
hdf5_path=TRIM(hdf5_path)//"/"//TRIM(path)
CALL hdf5_write(data,TRIM(self%file_path),TRIM(hdf5_path),single_prec)
attr_data='Scalar'
CALL hdf5_add_string_attribute(TRIM(self%file_path),TRIM(hdf5_path),'TYPE',[attr_data])
SELECT CASE(centering)
  CASE(1)
    attr_data='Node'
    CALL hdf5_add_string_attribute(TRIM(self%file_path),TRIM(hdf5_path),'CENTERING',[attr_data])
  CASE(2)
    attr_data='Cell'
    CALL hdf5_add_string_attribute(TRIM(self%file_path),TRIM(hdf5_path),'CENTERING',[attr_data])
  CASE DEFAULT
    CALL oft_abort('Unknown field centering','xdmf_write_scalar',__FILE__)
END SELECT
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
CHARACTER(LEN=80) :: attr_data
IF(.NOT.oft_file_exist(TRIM(self%file_path)))CALL oft_abort("File does not exist", &
  "xdmf_write_vector",__FILE__)
grid_lower = TRIM(grid_name)
CALL string_to_lower(grid_lower)
hdf5_path=TRIM(self%group_name)//"/"//TRIM(grid_lower)//"/"//TRIM(hdf5_ts_str(self%n_ts))
IF(.NOT.hdf5_field_exist(TRIM(self%file_path),TRIM(hdf5_path)))CALL oft_abort("Timestep does not exist", &
  "xdmf_write_vector",__FILE__)
hdf5_path=TRIM(hdf5_path)//"/"//TRIM(path)
CALL hdf5_write(data,TRIM(self%file_path),TRIM(hdf5_path),single_prec)
attr_data='Vector'
CALL hdf5_add_string_attribute(TRIM(self%file_path),TRIM(hdf5_path),'TYPE',[attr_data])
SELECT CASE(centering)
  CASE(1)
    attr_data='Node'
    CALL hdf5_add_string_attribute(TRIM(self%file_path),TRIM(hdf5_path),'CENTERING',[attr_data])
  CASE(2)
    attr_data='Cell'
    CALL hdf5_add_string_attribute(TRIM(self%file_path),TRIM(hdf5_path),'CENTERING',[attr_data])
  CASE DEFAULT
    CALL oft_abort('Unknown field centering','xdmf_write_vector',__FILE__)
END SELECT
end subroutine xdmf_write_vector
!------------------------------------------------------------------------------
!> Get processor rank as string for HDF5 I/O
!------------------------------------------------------------------------------
function hdf5_proc_str(proc_ind) result(proc_str)
integer(i4), optional, intent(in) :: proc_ind
character(LEN=OFT_MPI_PLEN) :: proc_str
100 FORMAT (I OFT_MPI_PLEN.OFT_MPI_PLEN)
IF(PRESENT(proc_ind))THEN
  write(proc_str,100)proc_ind+1
ELSE
  write(proc_str,100)oft_env%rank+1
END IF
end function hdf5_proc_str
!------------------------------------------------------------------------------
!> Get timestep index as string for HDF5 I/O
!------------------------------------------------------------------------------
function hdf5_ts_str(ts_in) result(ts_str)
integer(i4), optional, intent(in) :: ts_in
character(LEN=OFT_MPI_PLEN) :: ts_str
100 FORMAT (I OFT_MPI_PLEN.OFT_MPI_PLEN)
IF(PRESENT(ts_in))THEN
  write(ts_str,100)ts_in
ELSE
  write(ts_str,100)hdf5_ts
END IF
end function hdf5_ts_str
!------------------------------------------------------------------------------
!> Test for exitence of a file
!!
!! @result Logical flag indicating existence
!------------------------------------------------------------------------------
function oft_file_exist(filepath) result(exists)
character(LEN=*), intent(in) :: filepath !< Path to file
logical :: exists
INQUIRE(FILE=TRIM(filepath),EXIST=exists)
end function oft_file_exist
!------------------------------------------------------------------------------
!> Test for exitence of a field in a HDF5 file
!!
!! @result Logical flag indicating existence of field and file
!------------------------------------------------------------------------------
function hdf5_file_size(filepath) result(sizes)
character(LEN=*), intent(in) :: filepath !< Path to file
integer :: error
logical :: exists
integer(HID_T) :: file_id
integer(HSSIZE_T) :: sizes(2)
exists=oft_file_exist(filepath)
sizes=-1
IF(.NOT.exists)RETURN
DEBUG_STACK_PUSH
!---Try to open file as HDF5 file
call hdf5_lib_init
call h5fopen_f(TRIM(filepath), H5F_ACC_RDONLY_F, file_id, error)
IF(error/=0)THEN
  call hdf5_lib_finalize
  DEBUG_STACK_POP
  RETURN
END IF
CALL H5Fget_filesize_f(file_id,sizes(1),error)
CALL H5Fget_freespace_f(file_id,sizes(2),error)
!---Close file and finalize HDF5
call h5fclose_f(file_id, error)
call hdf5_lib_finalize
DEBUG_STACK_POP
end function hdf5_file_size
!------------------------------------------------------------------------------
!> Initialize the HDF5 Fortran interface (reference counted)
!!
!! Every call must be matched by a call to \ref oft_io::hdf5_lib_finalize.
!! The interface is only initialized by the first call and closed by the matching
!! last call to \ref oft_io::hdf5_lib_finalize, so nested use (eg. while a
!! \ref oft_io::hdf5_file handle is open) does not invalidate HDF5 identifiers.
!------------------------------------------------------------------------------
subroutine hdf5_lib_init()
integer :: error
IF(hdf5_lib_count==0)THEN
  CALL h5open_f(error)
  IF(error/=0)CALL oft_abort('Error initializing HDF5 interface','hdf5_lib_init',__FILE__)
END IF
hdf5_lib_count=hdf5_lib_count+1
end subroutine hdf5_lib_init
!------------------------------------------------------------------------------
!> Release the HDF5 Fortran interface (reference counted)
!!
!! See \ref oft_io::hdf5_lib_init
!------------------------------------------------------------------------------
subroutine hdf5_lib_finalize()
integer :: error
IF(hdf5_lib_count<=0)RETURN
hdf5_lib_count=hdf5_lib_count-1
IF(hdf5_lib_count==0)CALL h5close_f(error)
end subroutine hdf5_lib_finalize
!------------------------------------------------------------------------------
!> Is this rank responsible for non-distributed data in a file handle?
!!
!! For serial handles this is always true, for parallel handles this is rank 0.
!------------------------------------------------------------------------------
function hdf5_is_root(handle) result(is_root)
type(hdf5_file), intent(in) :: handle !< File handle
logical :: is_root
is_root=(.NOT.handle%parallel).OR.(oft_env%rank==0)
end function hdf5_is_root
!------------------------------------------------------------------------------
!> Broadcast logical value from rank 0 (no-op without MPI)
!------------------------------------------------------------------------------
subroutine hdf5_bcast_l(val)
logical, intent(inout) :: val !< Value to broadcast
#ifdef HAVE_MPI
integer(i4) :: ierr
IF(oft_env%nprocs==1)RETURN
CALL MPI_Bcast(val,1,OFT_MPI_LOGICAL,0,oft_env%comm,ierr)
IF(ierr/=0)CALL oft_abort('Error in MPI_Bcast','hdf5_bcast_l',__FILE__)
#endif
end subroutine hdf5_bcast_l
!------------------------------------------------------------------------------
!> Broadcast integer(i4) values from rank 0 (no-op without MPI)
!------------------------------------------------------------------------------
subroutine hdf5_bcast_i4(vals,n)
integer(i4), intent(in) :: n !< Number of values
integer(i4), intent(inout) :: vals(n) !< Values to broadcast
#ifdef HAVE_MPI
integer(i4) :: ierr
IF(oft_env%nprocs==1.OR.n<=0)RETURN
CALL MPI_Bcast(vals,n,OFT_MPI_I4,0,oft_env%comm,ierr)
IF(ierr/=0)CALL oft_abort('Error in MPI_Bcast','hdf5_bcast_i4',__FILE__)
#endif
end subroutine hdf5_bcast_i4
!------------------------------------------------------------------------------
!> Broadcast integer(i8) values from rank 0 (no-op without MPI)
!------------------------------------------------------------------------------
subroutine hdf5_bcast_i8(vals,n)
integer(i4), intent(in) :: n !< Number of values
integer(i8), intent(inout) :: vals(n) !< Values to broadcast
#ifdef HAVE_MPI
integer(i4) :: ierr
IF(oft_env%nprocs==1.OR.n<=0)RETURN
CALL MPI_Bcast(vals,n,OFT_MPI_I8,0,oft_env%comm,ierr)
IF(ierr/=0)CALL oft_abort('Error in MPI_Bcast','hdf5_bcast_i8',__FILE__)
#endif
end subroutine hdf5_bcast_i8
!------------------------------------------------------------------------------
!> Broadcast real(r8) values from rank 0 (no-op without MPI)
!------------------------------------------------------------------------------
subroutine hdf5_bcast_r8(vals,n)
integer(i4), intent(in) :: n !< Number of values
real(r8), intent(inout) :: vals(n) !< Values to broadcast
#ifdef HAVE_MPI
integer(i4) :: ierr
IF(oft_env%nprocs==1.OR.n<=0)RETURN
CALL MPI_Bcast(vals,n,OFT_MPI_R8,0,oft_env%comm,ierr)
IF(ierr/=0)CALL oft_abort('Error in MPI_Bcast','hdf5_bcast_r8',__FILE__)
#endif
end subroutine hdf5_bcast_r8
!------------------------------------------------------------------------------
!> Broadcast character values from rank 0 (no-op without MPI)
!------------------------------------------------------------------------------
subroutine hdf5_bcast_chars(vals,n)
integer(i4), intent(in) :: n !< Number of strings
character(LEN=*), intent(inout) :: vals(n) !< Strings to broadcast
#ifdef HAVE_MPI
integer(i4) :: ierr
IF(oft_env%nprocs==1.OR.n*LEN(vals)<=0)RETURN
CALL MPI_Bcast(vals,n*LEN(vals),OFT_MPI_CHAR,0,oft_env%comm,ierr)
IF(ierr/=0)CALL oft_abort('Error in MPI_Bcast','hdf5_bcast_chars',__FILE__)
#endif
end subroutine hdf5_bcast_chars
#ifdef HAVE_PHDF5
!------------------------------------------------------------------------------
!> Create a file access property list for MPI-IO on `oft_env%comm`
!------------------------------------------------------------------------------
subroutine hdf5_mpio_fapl(plist_id)
integer(HID_T), intent(out) :: plist_id !< Property list (must be closed by caller)
integer :: error
CALL h5pcreate_f(H5P_FILE_ACCESS_F, plist_id, error)
IF(error/=0)CALL oft_abort('Error creating property list','hdf5_mpio_fapl',__FILE__)
#ifdef OFT_MPI_F08
CALL h5pset_fapl_mpio_f(plist_id, oft_env%comm%MPI_VAL, MPI_INFO_NULL%MPI_VAL, error)
#else
CALL h5pset_fapl_mpio_f(plist_id, oft_env%comm, MPI_INFO_NULL, error)
#endif
IF(error/=0)CALL oft_abort('Error setting MPI-IO driver','hdf5_mpio_fapl',__FILE__)
end subroutine hdf5_mpio_fapl
#endif
!------------------------------------------------------------------------------
!> Test for existence of an object in an open HDF5 file
!!
!! Each level of `path` is checked in turn so that missing groups do not
!! produce HDF5 errors.
!!
!! @result Logical flag indicating existence of object
!------------------------------------------------------------------------------
function hdf5_path_exists(file_id,path,warn_case) result(exists)
integer(HID_T), intent(in) :: file_id !< Open HDF5 file
character(LEN=*), intent(in) :: path !< Path of object in file
logical, intent(in) :: warn_case !< Warn if a lowercase variant of the path exists?
integer :: error,subpath
logical :: exists,exists_lc
character(LEN=:), allocatable :: path_lc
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
end function hdf5_path_exists
!------------------------------------------------------------------------------
!> Open (or create) an HDF5 file and return a handle for use with other routines
!!
!! The handle can be passed to \ref oft_io::hdf5_write, \ref oft_io::hdf5_read,
!! \ref oft_io::hdf5_field_exist, and related routines (`handle=` argument) to perform
!! several operations on a file while only opening and closing it once. The handle must be
!! closed with \ref oft_io::hdf5_close_file.
!!
!! With `parallel=.TRUE.` this call, all calls using the handle, and
!! \ref oft_io::hdf5_close_file are collective over `oft_env%comm`. See
!! \ref oft_io::hdf5_file for details.
!------------------------------------------------------------------------------
subroutine hdf5_open_file(handle,filename,create,readonly,parallel,persistent_space_tracking,success,wait)
type(hdf5_file), intent(inout) :: handle !< File handle
character(LEN=*), intent(in) :: filename !< Name of file
logical, optional, intent(in) :: create !< Create a new file, replacing any existing file (default: `.FALSE.`)
logical, optional, intent(in) :: readonly !< Open existing file read-only (default: `.FALSE.`)
logical, optional, intent(in) :: parallel !< Open file collectively on all ranks (default: `.FALSE.`)
logical, optional, intent(in) :: persistent_space_tracking !< Track free space in new file (default: `.FALSE.`)
logical, optional, intent(out) :: success !< File opened successfully? (abort on failure if not present)
!> Wait up to `OFT_HDF5_WAIT` seconds for an existing file to become visible (parallel only,
!! default: `.TRUE.`). Use `.FALSE.` when the file may legitimately be absent.
logical, optional, intent(in) :: wait
integer :: i,nwait,error,ierr
integer(i4), parameter :: zero=0,one=1
integer(HID_T) :: fapl_id,fcpl_id
integer(HSIZE_T) :: zero_size = 0
logical :: do_create,do_readonly,do_parallel,track_free,ok,ok_local
DEBUG_STACK_PUSH
IF(handle%is_open)CALL oft_abort('Handle already open for file: '//TRIM(handle%filename), &
  'hdf5_open_file',__FILE__)
do_create=.FALSE.
IF(PRESENT(create))do_create=create
do_readonly=.FALSE.
IF(PRESENT(readonly))do_readonly=readonly
do_parallel=.FALSE.
IF(PRESENT(parallel))do_parallel=parallel
IF(do_create.AND.do_readonly)CALL oft_abort('Cannot create a read-only file','hdf5_open_file',__FILE__)
IF(LEN_TRIM(filename)>OFT_PATH_SLEN)CALL oft_abort('Filename too long: '//TRIM(filename), &
  'hdf5_open_file',__FILE__)
!---Setup handle
handle%filename=TRIM(filename)
handle%parallel=do_parallel
handle%readonly=do_readonly
handle%mpio=.FALSE.
#ifdef HAVE_PHDF5
handle%mpio=do_parallel.AND.(oft_env%nprocs>1)
#endif
handle%has_id=handle%mpio.OR.hdf5_is_root(handle)
handle%id=-1
IF(do_create.AND.oft_debug_print(1).AND.hdf5_is_root(handle))WRITE(*,'(3A)')oft_indent, &
  'Creating HDF5 output file: ',TRIM(filename)
!---Wait for existing file to become visible (it may have been created on another node)
!---on each rank that will open it: all ranks with MPI-IO, otherwise only rank 0
ok=.TRUE.
IF(do_parallel.AND.(.NOT.do_create))THEN
  nwait=OFT_HDF5_WAIT
  IF(PRESENT(wait))THEN
    IF(.NOT.wait)nwait=1
  END IF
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
  IF(PRESENT(success))CALL h5eset_auto_f(zero,ierr)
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
      CALL h5pset_file_space_strategy_f(fcpl_id,H5F_FSPACE_STRATEGY_FSM_AGGR_F,.TRUE.,zero_size,ierr)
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
  IF(PRESENT(success))CALL h5eset_auto_f(one,ierr)
  IF(.NOT.ok)CALL hdf5_lib_finalize
END IF
!---Make result consistent across ranks
IF(do_parallel)THEN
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
end subroutine hdf5_open_file
!------------------------------------------------------------------------------
!> Close an HDF5 file handle opened with \ref oft_io::hdf5_open_file
!!
!! Collective for handles opened with `parallel=.TRUE.`
!------------------------------------------------------------------------------
subroutine hdf5_close_file(handle)
type(hdf5_file), intent(inout) :: handle !< File handle
integer :: error
IF(.NOT.handle%is_open)RETURN
DEBUG_STACK_PUSH
IF(handle%has_id)THEN
  CALL h5fclose_f(handle%id,error)
  IF(error/=0)CALL oft_warn('Error closing file: '//TRIM(handle%filename))
  CALL hdf5_lib_finalize
END IF
!---Ensure file is complete before any rank proceeds
IF(handle%parallel)CALL oft_mpi_barrier(error)
handle%id=-1
handle%is_open=.FALSE.
handle%has_id=.FALSE.
handle%mpio=.FALSE.
DEBUG_STACK_POP
end subroutine hdf5_close_file
!------------------------------------------------------------------------------
!> Get file handle for an operation, either from an existing handle or by opening the file
!!
!! Must be paired with \ref oft_io::hdf5_handle_end
!------------------------------------------------------------------------------
subroutine hdf5_handle_begin(fh,filename,routine,handle,write_access,ok)
type(hdf5_file), intent(out) :: fh !< Handle to use for operation
character(LEN=*), intent(in) :: filename !< Name of file (used if `handle` is not present)
character(LEN=*), intent(in) :: routine !< Name of calling routine (for errors)
type(hdf5_file), optional, intent(in) :: handle !< Existing open handle
logical, intent(in) :: write_access !< Write access required?
logical, optional, intent(out) :: ok !< File available? (abort on failure if not present)
logical :: success
IF(PRESENT(handle))THEN
  IF(.NOT.handle%is_open)CALL oft_abort('File handle is not open',routine,__FILE__)
  IF(write_access.AND.handle%readonly)CALL oft_abort('File opened read-only: '//TRIM(handle%filename), &
    routine,__FILE__)
  fh=handle
  IF(PRESENT(ok))ok=.TRUE.
ELSE
  CALL hdf5_open_file(fh,filename,readonly=(.NOT.write_access),success=success)
  IF(PRESENT(ok))THEN
    ok=success
  ELSE
    IF(.NOT.success)CALL oft_abort('Error opening file: '//TRIM(filename),routine,__FILE__)
  END IF
END IF
end subroutine hdf5_handle_begin
!------------------------------------------------------------------------------
!> Finish operation started with \ref oft_io::hdf5_handle_begin
!!
!! Closes the file if it was opened by \ref oft_io::hdf5_handle_begin
!------------------------------------------------------------------------------
subroutine hdf5_handle_end(fh,handle)
type(hdf5_file), intent(inout) :: fh !< Handle used for operation
type(hdf5_file), optional, intent(in) :: handle !< Existing open handle
IF(.NOT.PRESENT(handle))CALL hdf5_close_file(fh)
end subroutine hdf5_handle_end
!------------------------------------------------------------------------------
!> Remove existing object before it is (re)written
!------------------------------------------------------------------------------
subroutine hdf5_remove_existing(fh,path)
type(hdf5_file), intent(in) :: fh !< File handle
character(LEN=*), intent(in) :: path !< Path of object in file
integer :: error
IF(.NOT.fh%has_id)RETURN
IF(hdf5_path_exists(fh%id,path,hdf5_is_root(fh)))THEN
  IF(hdf5_is_root(fh))CALL oft_warn('Overwriting existing object "'//TRIM(path)//'" in file '//TRIM(fh%filename))
  CALL h5ldelete_f(fh%id, "/"//TRIM(path), error)
  IF(error/=0)CALL oft_abort('Error deleting object','hdf5_remove_existing',__FILE__)
END IF
end subroutine hdf5_remove_existing
!------------------------------------------------------------------------------
!> Test for exitence of a field in a HDF5 file
!!
!! @result Logical flag indicating existence of field and file
!------------------------------------------------------------------------------
function hdf5_field_exist(filepath,path,handle) result(exists)
character(LEN=*), intent(in) :: filepath !< Path to file
character(LEN=*), intent(in) :: path !< Path of field in file
type(hdf5_file), optional, intent(in) :: handle !< Open file handle (optional)
integer :: error
integer(HID_T) :: file_id
logical :: exists
IF(PRESENT(handle))THEN
  IF(.NOT.handle%is_open)CALL oft_abort('File handle is not open','hdf5_field_exist',__FILE__)
  exists=.FALSE.
  IF(hdf5_is_root(handle))exists=hdf5_path_exists(handle%id,path,.TRUE.)
  IF(handle%parallel)CALL hdf5_bcast_l(exists)
  RETURN
END IF
exists=oft_file_exist(filepath)
IF(.NOT.exists)RETURN
DEBUG_STACK_PUSH
!---Try to open file as HDF5 file
call hdf5_lib_init
call h5fopen_f(TRIM(filepath), H5F_ACC_RDONLY_F, file_id, error)
IF(error/=0)THEN
  exists=.FALSE.
ELSE
  exists=hdf5_path_exists(file_id,path,.TRUE.)
  call h5fclose_f(file_id, error)
END IF
call hdf5_lib_finalize
DEBUG_STACK_POP
end function hdf5_field_exist
!------------------------------------------------------------------------------
!> Get dimensions of a dataset in an open HDF5 file
!------------------------------------------------------------------------------
subroutine hdf5_dset_sizes(file_id,path,ndims,dim_sizes)
integer(HID_T), intent(in) :: file_id !< Open HDF5 file
character(LEN=*), intent(in) :: path !< Path of field in file
integer(4), intent(out)  :: ndims !< Number of dimensions in field (<0 on error)
integer(4), allocatable, dimension(:), intent(out) :: dim_sizes !< Size of each dimension
integer(4) :: error
integer(hsize_t), allocatable, dimension(:) :: tmp_sizes,maxdims
integer(HID_T) :: dset_id,dspace_id
CALL h5dopen_f(file_id, "/"//TRIM(path), dset_id, error)
IF(error==0)THEN
  CALL h5dget_space_f(dset_id, dspace_id, error)
  IF(error==0)THEN
    CALL h5sget_simple_extent_ndims_f(dspace_id, ndims, error)
    IF(error==0)THEN
      ALLOCATE(dim_sizes(ndims),tmp_sizes(ndims),maxdims(ndims))
      CALL h5sget_simple_extent_dims_f(dspace_id, tmp_sizes, maxdims, error)
      IF(error>=0)THEN
        dim_sizes=INT(tmp_sizes,4)
      ELSE
        ndims=-6
        DEALLOCATE(dim_sizes)
      END IF
      DEALLOCATE(tmp_sizes,maxdims)
      !---Close dataspace/set
      call h5sclose_f(dspace_id, error)
    ELSE
      ndims=-5
    END IF
    call h5dclose_f(dset_id, error)
  ELSE
    ndims=-4
  END IF
ELSE
  ndims=-3
END IF
end subroutine hdf5_dset_sizes
!------------------------------------------------------------------------------
!> Get dimensions of a field in a HDF5 file
!------------------------------------------------------------------------------
subroutine hdf5_field_get_sizes(filepath,path,ndims,dim_sizes,handle)
character(LEN=*), intent(in) :: filepath !< Path to file
character(LEN=*), intent(in) :: path !< Path of field in file
integer(4), intent(out)  :: ndims !< Number of dimensions in field
integer(4), allocatable, dimension(:), intent(out) :: dim_sizes !< Size of each dimension
type(hdf5_file), optional, intent(in) :: handle !< Open file handle (optional)
integer(4) :: access_flag,error,ntmp(1)
integer(HID_T) :: file_id
ndims=-1
IF(PRESENT(handle))THEN
  IF(.NOT.handle%is_open)CALL oft_abort('File handle is not open','hdf5_field_get_sizes',__FILE__)
  IF(hdf5_is_root(handle))THEN
    IF(hdf5_path_exists(handle%id,path,.TRUE.))CALL hdf5_dset_sizes(handle%id,path,ndims,dim_sizes)
  END IF
  IF(handle%parallel)THEN
    ntmp=ndims
    CALL hdf5_bcast_i4(ntmp,1)
    ndims=ntmp(1)
    IF(ndims>0)THEN
      IF(.NOT.hdf5_is_root(handle))ALLOCATE(dim_sizes(ndims))
      CALL hdf5_bcast_i4(dim_sizes,ndims)
    END IF
  END IF
  RETURN
END IF
IF(.NOT.hdf5_field_exist(filepath,path))RETURN
DEBUG_STACK_PUSH
!---Try to open file as HDF5 file
access_flag=H5F_ACC_RDONLY_F
call hdf5_lib_init
call h5fopen_f(TRIM(filepath), access_flag, file_id, error)
IF(error==0)THEN
  CALL hdf5_dset_sizes(file_id,path,ndims,dim_sizes)
  call h5fclose_f(file_id, error)
ELSE
  ndims=-2
END IF
call hdf5_lib_finalize
DEBUG_STACK_POP
end subroutine hdf5_field_get_sizes
!------------------------------------------------------------------------------
!> Create an empty HDF5 output file
!!
!! Equivalent to \ref oft_io::hdf5_open_file with `create=.TRUE.` followed by
!! \ref oft_io::hdf5_close_file.
!------------------------------------------------------------------------------
subroutine hdf5_create_file(filename,persistent_space_tracking)
character(LEN=*), intent(in) :: filename !< Name of file to be created
logical, optional, intent(in) :: persistent_space_tracking !< Track free space in file?
type(hdf5_file) :: handle
DEBUG_STACK_PUSH
CALL hdf5_open_file(handle,filename,create=.TRUE.,persistent_space_tracking=persistent_space_tracking)
CALL hdf5_close_file(handle)
DEBUG_STACK_POP
end subroutine hdf5_create_file
!------------------------------------------------------------------------------
!> Create HDF5 group in existing file
!------------------------------------------------------------------------------
subroutine hdf5_create_group(filename,group_name,handle)
character(LEN=*), intent(in) :: filename !< Name of HDF5 file
character(LEN=*), intent(in) :: group_name !< Group path
type(hdf5_file), optional, intent(in) :: handle !< Open file handle (optional)
integer :: error
integer(HID_T) :: grp_id
type(hdf5_file) :: fh
DEBUG_STACK_PUSH
CALL hdf5_handle_begin(fh,filename,'hdf5_create_group',handle,.TRUE.)
IF(fh%has_id)THEN
  CALL h5gcreate_f(fh%id, "/"//TRIM(group_name), grp_id, error)
  IF(error==0)CALL h5gclose_f(grp_id, error)
END IF
CALL hdf5_handle_end(fh,handle)
DEBUG_STACK_POP
end subroutine hdf5_create_group
!------------------------------------------------------------------------------
!> Delete HDF5 object in existing file
!------------------------------------------------------------------------------
subroutine hdf5_delete_obj(filename,obj_path,handle)
character(LEN=*), intent(in) :: filename !< Name of HDF5 file
character(LEN=*), intent(in) :: obj_path !< Object path
type(hdf5_file), optional, intent(in) :: handle !< Open file handle (optional)
integer :: error
type(hdf5_file) :: fh
DEBUG_STACK_PUSH
CALL hdf5_handle_begin(fh,filename,'hdf5_delete_obj',handle,.TRUE.)
IF(fh%has_id)THEN
  CALL h5ldelete_f(fh%id, "/"//TRIM(obj_path), error)
  IF(error/=0)CALL oft_abort('Error deleting object','hdf5_delete_obj',__FILE__)
END IF
CALL hdf5_handle_end(fh,handle)
DEBUG_STACK_POP
end subroutine hdf5_delete_obj
!------------------------------------------------------------------------------
!> Add string attribute to existing object (group or dataset)
!------------------------------------------------------------------------------
subroutine hdf5_add_string_attribute(filename,objname,aname,attr_data,handle)
character(LEN=*), intent(in) :: filename !< Name of HDF5 file
character(LEN=*), intent(in) :: objname !< Name of object (dataset or group)
character(LEN=*), intent(in) :: aname !< Attribute name
character(LEN=80), dimension(:), intent(in) :: attr_data !< Attribute data (80-character lines)
type(hdf5_file), optional, intent(in) :: handle !< Open file handle (optional)
integer :: arank,error
integer(HID_T) :: obj_id,aspace_id,atype_id,attr_id
INTEGER(SIZE_T) :: attrlen
INTEGER(HSIZE_T), DIMENSION(1) :: adims
type(hdf5_file) :: fh
DEBUG_STACK_PUSH
CALL hdf5_handle_begin(fh,filename,'hdf5_add_string_attribute',handle,.TRUE.)
IF(fh%has_id)THEN
  !---Open an existing object
  CALL h5oopen_f(fh%id, objname, obj_id, error)
  IF(error/=0)THEN
    CALL hdf5_handle_end(fh,handle)
    CALL oft_abort('Error opening object','hdf5_add_string_attribute',__FILE__)
  END IF
  !---Create scalar data space for the attribute
  arank=1
  adims = SIZE(attr_data)
  CALL h5screate_simple_f(arank, adims, aspace_id, error)
  !---Create datatype for the attribute
  CALL h5tcopy_f(H5T_NATIVE_CHARACTER, atype_id, error)
  attrlen = 80
  CALL h5tset_size_f(atype_id, attrlen, error)
  !---Create attribute and write data
  CALL h5acreate_f(obj_id, aname, atype_id, aspace_id, attr_id, error)
  CALL h5awrite_f(attr_id, atype_id, attr_data, adims, error)
  !---Close HDF5 objects
  CALL h5aclose_f(attr_id, error)
  CALL h5tclose_f(atype_id, error)
  CALL h5sclose_f(aspace_id, error)
  CALL h5oclose_f(obj_id, error)
END IF
CALL hdf5_handle_end(fh,handle)
DEBUG_STACK_POP
end subroutine hdf5_add_string_attribute
!------------------------------------------------------------------------------
!> String implementation of \ref oft_io::hdf5_write
!------------------------------------------------------------------------------
subroutine hdf5_write_string(string,filename,path,handle)
character(LEN=*), intent(in) :: string !< String to write to file
character(LEN=*), intent(in) :: filename !< Path to file
character(LEN=*), intent(in) :: path !< Variable path in file
type(hdf5_file), optional, intent(in) :: handle !< Open file handle (optional)
integer(i4) :: error
integer(i4), parameter :: one=1
integer(HID_T) :: dspace_id,dset_id
INTEGER(HSIZE_T), DIMENSION(1) :: dims
type(hdf5_file) :: fh
DEBUG_STACK_PUSH
CALL hdf5_handle_begin(fh,filename,'hdf5_write_string',handle,.TRUE.)
IF(fh%has_id)THEN
  CALL hdf5_remove_existing(fh,path)
  !---Create dataset and perform write
  dims=LEN(string)
  call h5screate_simple_f(one,dims,dspace_id,error)
  call h5dcreate_f(fh%id, "/"//TRIM(path), H5T_NATIVE_CHARACTER, &
    dspace_id, dset_id, error)
  IF(hdf5_is_root(fh))call h5dwrite_f(dset_id, H5T_NATIVE_CHARACTER, string, dims, error)
  !---Close dataset
  call h5dclose_f(dset_id, error)
  call h5sclose_f(dspace_id, error)
END IF
CALL hdf5_handle_end(fh,handle)
DEBUG_STACK_POP
end subroutine hdf5_write_string
!------------------------------------------------------------------------------
!> real(r8) scalar implementation of \ref oft_io::hdf5_write
!------------------------------------------------------------------------------
subroutine hdf5_write_scalar_r8(val,filename,path,single_prec,handle)
real(r8), intent(in) :: val !< Value to write to file
character(LEN=*), intent(in) :: filename !< Path to file
character(LEN=*), intent(in) :: path !< Variable path in file
logical, optional, intent(in) :: single_prec !< Save as single precision?
type(hdf5_file), optional, intent(in) :: handle !< Open file handle (optional)
real(r8) :: tmpval(1)
tmpval(1)=val
CALL hdf5_write_1d_r8(tmpval,filename,path,single_prec,handle)
end subroutine hdf5_write_scalar_r8
!------------------------------------------------------------------------------
!> integer(i4) scalar implementation of \ref oft_io::hdf5_write
!------------------------------------------------------------------------------
subroutine hdf5_write_scalar_l(val,filename,path,handle)
logical, intent(in) :: val !< Value to write to file
character(LEN=*), intent(in) :: filename !< Path to file
character(LEN=*), intent(in) :: path !< Variable path in file
type(hdf5_file), optional, intent(in) :: handle !< Open file handle (optional)
integer(i4) :: tmpval(1)
DEBUG_STACK_PUSH
IF(val)THEN
  tmpval(1)=1
ELSE
  tmpval(1)=0
END IF
CALL hdf5_write_1d_i4(tmpval,filename,path,handle)
DEBUG_STACK_POP
end subroutine hdf5_write_scalar_l
!------------------------------------------------------------------------------
!> integer(i4) scalar implementation of \ref oft_io::hdf5_write
!------------------------------------------------------------------------------
subroutine hdf5_write_scalar_i4(val,filename,path,handle)
integer(i4), intent(in) :: val !< Value to write to file
character(LEN=*), intent(in) :: filename !< Path to file
character(LEN=*), intent(in) :: path !< Variable path in file
type(hdf5_file), optional, intent(in) :: handle !< Open file handle (optional)
integer(i4) :: tmpval(1)
DEBUG_STACK_PUSH
tmpval(1)=val
CALL hdf5_write_1d_i4(tmpval,filename,path,handle)
DEBUG_STACK_POP
end subroutine hdf5_write_scalar_i4
!------------------------------------------------------------------------------
!> integer(i8) scalar implementation of \ref oft_io::hdf5_write
!------------------------------------------------------------------------------
subroutine hdf5_write_scalar_i8(val,filename,path,handle)
integer(i8), intent(in) :: val !< Value to write to file
character(LEN=*), intent(in) :: filename !< Path to file
character(LEN=*), intent(in) :: path !< Variable path in file
type(hdf5_file), optional, intent(in) :: handle !< Open file handle (optional)
integer(i8) :: tmpval(1)
DEBUG_STACK_PUSH
tmpval(1)=val
CALL hdf5_write_1d_i8(tmpval,filename,path,handle)
DEBUG_STACK_POP
end subroutine hdf5_write_scalar_i8
!------------------------------------------------------------------------------
!> real(r8) 1D array implementation of \ref oft_io::hdf5_write
!------------------------------------------------------------------------------
subroutine hdf5_write_1d_r8(array,filename,path,single_prec,handle)
real(r8), intent(in) :: array(:) !< Values to write to file
character(LEN=*), intent(in) :: filename !< Path to file
character(LEN=*), intent(in) :: path !< Variable path in file
logical, optional, intent(in) :: single_prec !< Save as single precision?
type(hdf5_file), optional, intent(in) :: handle !< Open file handle (optional)
logical :: write_single
integer(i4) :: error
integer(i4), parameter :: one=1
integer(HID_T) :: dspace_id,dset_id
INTEGER(HSIZE_T), DIMENSION(1) :: dims
type(hdf5_file) :: fh
DEBUG_STACK_PUSH
!---Write at lower precision?
write_single=.FALSE.
IF(PRESENT(single_prec))write_single=single_prec
CALL hdf5_handle_begin(fh,filename,'hdf5_write_1d_r8',handle,.TRUE.)
IF(fh%has_id)THEN
  CALL hdf5_remove_existing(fh,path)
  !---Create dataset and perform write
  dims=SHAPE(array)
  call h5screate_simple_f(one,dims,dspace_id,error)
  IF(write_single)THEN
    call h5dcreate_f(fh%id, "/"//TRIM(path), H5T_NATIVE_REAL, &
      dspace_id, dset_id, error)
    IF(hdf5_is_root(fh))call h5dwrite_f(dset_id, H5T_NATIVE_REAL, REAL(array,4), dims, error)
  ELSE
    call h5dcreate_f(fh%id, "/"//TRIM(path), H5T_NATIVE_DOUBLE, &
      dspace_id, dset_id, error)
    IF(hdf5_is_root(fh))call h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, array, dims, error)
  END IF
  !---Close dataset
  call h5dclose_f(dset_id, error)
  call h5sclose_f(dspace_id, error)
END IF
CALL hdf5_handle_end(fh,handle)
DEBUG_STACK_POP
end subroutine hdf5_write_1d_r8
!------------------------------------------------------------------------------
!> integer(i4) 1D array implementation of \ref oft_io::hdf5_write
!------------------------------------------------------------------------------
subroutine hdf5_write_1d_i4(array,filename,path,handle)
integer(i4), intent(in) :: array(:) !< Values to write to file
character(LEN=*), intent(in) :: filename !< Path to file
character(LEN=*), intent(in) :: path !< Variable path in file
type(hdf5_file), optional, intent(in) :: handle !< Open file handle (optional)
integer(i4) :: error
integer(i4), parameter :: one=1
integer(HID_T) :: dspace_id,dset_id
INTEGER(HSIZE_T), DIMENSION(1) :: dims
type(hdf5_file) :: fh
DEBUG_STACK_PUSH
CALL hdf5_handle_begin(fh,filename,'hdf5_write_1d_i4',handle,.TRUE.)
IF(fh%has_id)THEN
  CALL hdf5_remove_existing(fh,path)
  !---Create dataset and perform write
  dims=SHAPE(array)
  call h5screate_simple_f(one,dims,dspace_id,error)
  call h5dcreate_f(fh%id, "/"//TRIM(path), H5T_NATIVE_INTEGER, &
    dspace_id, dset_id, error)
  IF(hdf5_is_root(fh))call h5dwrite_f(dset_id, H5T_NATIVE_INTEGER, array, dims, error)
  !---Close dataset
  call h5dclose_f(dset_id, error)
  call h5sclose_f(dspace_id, error)
END IF
CALL hdf5_handle_end(fh,handle)
DEBUG_STACK_POP
end subroutine hdf5_write_1d_i4
!------------------------------------------------------------------------------
!> integer(i8) 1D array implementation of \ref oft_io::hdf5_write
!------------------------------------------------------------------------------
subroutine hdf5_write_1d_i8(array,filename,path,handle)
integer(i8), intent(in) :: array(:) !< Values to write to file
character(LEN=*), intent(in) :: filename !< Path to file
character(LEN=*), intent(in) :: path !< Variable path in file
type(hdf5_file), optional, intent(in) :: handle !< Open file handle (optional)
integer(i4) :: error
integer(i4), parameter :: one=1
integer(HID_T) :: dspace_id,dset_id
INTEGER(HSIZE_T), DIMENSION(1) :: dims
type(hdf5_file) :: fh
DEBUG_STACK_PUSH
CALL hdf5_handle_begin(fh,filename,'hdf5_write_1d_i8',handle,.TRUE.)
IF(fh%has_id)THEN
  CALL hdf5_remove_existing(fh,path)
  !---Create dataset and perform write
  dims=SHAPE(array)
  call h5screate_simple_f(one,dims,dspace_id,error)
  call h5dcreate_f(fh%id, "/"//TRIM(path), H5T_STD_I64LE, &
    dspace_id, dset_id, error)
  IF(hdf5_is_root(fh))call h5dwrite_f(dset_id, H5T_STD_I64LE, array, dims, error)
  !---Close dataset
  call h5dclose_f(dset_id, error)
  call h5sclose_f(dspace_id, error)
END IF
CALL hdf5_handle_end(fh,handle)
DEBUG_STACK_POP
end subroutine hdf5_write_1d_i8
!------------------------------------------------------------------------------
!> real(r8) 2D array implementation of \ref oft_io::hdf5_write
!------------------------------------------------------------------------------
subroutine hdf5_write_2d_r8(array,filename,path,single_prec,handle)
real(r8), intent(in) :: array(:,:) !< Values to write to file
character(LEN=*), intent(in) :: filename !< Path to file
character(LEN=*), intent(in) :: path !< Variable path in file
logical, optional, intent(in) :: single_prec !< Save as single precision?
type(hdf5_file), optional, intent(in) :: handle !< Open file handle (optional)
logical :: write_single
integer(i4) :: error
integer(i4), parameter :: two=2
integer(HID_T) :: dspace_id,dset_id
INTEGER(HSIZE_T), DIMENSION(2) :: dims
type(hdf5_file) :: fh
DEBUG_STACK_PUSH
!---Write at lower precision?
write_single=.FALSE.
IF(PRESENT(single_prec))write_single=single_prec
CALL hdf5_handle_begin(fh,filename,'hdf5_write_2d_r8',handle,.TRUE.)
IF(fh%has_id)THEN
  CALL hdf5_remove_existing(fh,path)
  !---Create dataset and perform write
  dims=SHAPE(array)
  call h5screate_simple_f(two,dims,dspace_id,error)
  IF(write_single)THEN
    call h5dcreate_f(fh%id, "/"//TRIM(path), H5T_NATIVE_REAL, &
      dspace_id, dset_id, error)
    IF(hdf5_is_root(fh))call h5dwrite_f(dset_id, H5T_NATIVE_REAL, REAL(array,4), dims, error)
  ELSE
    call h5dcreate_f(fh%id, "/"//TRIM(path), H5T_NATIVE_DOUBLE, &
      dspace_id, dset_id, error)
    IF(hdf5_is_root(fh))call h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, array, dims, error)
  END IF
  !---Close dataset
  call h5dclose_f(dset_id, error)
  call h5sclose_f(dspace_id, error)
END IF
CALL hdf5_handle_end(fh,handle)
DEBUG_STACK_POP
end subroutine hdf5_write_2d_r8
!------------------------------------------------------------------------------
!> integer(i4) 2D array implementation of \ref oft_io::hdf5_write
!------------------------------------------------------------------------------
subroutine hdf5_write_2d_i4(array,filename,path,handle)
integer(i4), intent(in) :: array(:,:) !< Values to write to file
character(LEN=*), intent(in) :: filename !< Path to file
character(LEN=*), intent(in) :: path !< Variable path in file
type(hdf5_file), optional, intent(in) :: handle !< Open file handle (optional)
integer(i4) :: error
integer(i4), parameter :: two=2
integer(HID_T) :: dspace_id,dset_id
INTEGER(HSIZE_T), DIMENSION(2) :: dims
type(hdf5_file) :: fh
DEBUG_STACK_PUSH
CALL hdf5_handle_begin(fh,filename,'hdf5_write_2d_i4',handle,.TRUE.)
IF(fh%has_id)THEN
  CALL hdf5_remove_existing(fh,path)
  !---Create dataset and perform write
  dims=SHAPE(array)
  call h5screate_simple_f(two,dims,dspace_id,error)
  call h5dcreate_f(fh%id, "/"//TRIM(path), H5T_NATIVE_INTEGER, &
    dspace_id, dset_id, error)
  IF(hdf5_is_root(fh))call h5dwrite_f(dset_id, H5T_NATIVE_INTEGER, array, dims, error)
  !---Close dataset
  call h5dclose_f(dset_id, error)
  call h5sclose_f(dspace_id, error)
END IF
CALL hdf5_handle_end(fh,handle)
DEBUG_STACK_POP
end subroutine hdf5_write_2d_i4
!------------------------------------------------------------------------------
!> FE vector implementation of \ref oft_io::hdf5_write
!!
!! Collective: must be called by all ranks. If `handle` is present and the data is
!! distributed (`rst_info%full=.FALSE.`), it must be a parallel handle.
!------------------------------------------------------------------------------
subroutine hdf5_write_rst(rst_info,filename,path,handle)
type(hdf5_rst), intent(in) :: rst_info !< Restart data (structure containing data and mapping)
character(LEN=*), intent(in) :: filename !< Path to file
character(LEN=*), intent(in) :: path !< Variable path in file
type(hdf5_file), optional, intent(inout) :: handle !< Open file handle (optional)
integer(i4) :: error
type(hdf5_file) :: fh
DEBUG_STACK_PUSH
if(oft_debug_print(2))write(*,'(3A)')oft_indent,'Writing FE vector to file: ',TRIM(filename)
IF(PRESENT(handle))THEN
  IF(.NOT.handle%is_open)CALL oft_abort('File handle is not open','hdf5_write_rst',__FILE__)
  CALL hdf5_write_rst_fh(rst_info,path,handle)
ELSE
  !---Wait for any pending operations on file (eg. creation on head task)
  CALL oft_mpi_barrier(error)
  CALL hdf5_open_file(fh,filename,parallel=.TRUE.)
  CALL hdf5_write_rst_fh(rst_info,path,fh)
  CALL hdf5_close_file(fh)
END IF
DEBUG_STACK_POP
end subroutine hdf5_write_rst
!------------------------------------------------------------------------------
!> Write FE vector to open file (see \ref oft_io::hdf5_write_rst)
!------------------------------------------------------------------------------
subroutine hdf5_write_rst_fh(rst_info,path,fh)
type(hdf5_rst), intent(in) :: rst_info !< Restart data (structure containing data and mapping)
character(LEN=*), intent(in) :: path !< Variable path in file
type(hdf5_file), intent(inout) :: fh !< Open file handle
integer(i4) :: error
integer(i4), parameter :: one=1
integer(HID_T) :: dset_id
integer(HID_T) :: filespace,memspace
integer(HSIZE_T), DIMENSION(1) :: dims,count
integer(HSSIZE_T), DIMENSION(1) :: offset
#ifdef HAVE_PHDF5
integer(HID_T) :: plist_id
#else
integer(i4) :: i,chunk_count
integer(i8) :: chunk_offset
real(r8), allocatable, dimension(:) :: chunk
logical :: ok
#endif
IF(fh%readonly)CALL oft_abort('File opened read-only: '//TRIM(fh%filename),'hdf5_write_rst',__FILE__)
IF((.NOT.rst_info%full).AND.(.NOT.fh%parallel).AND.(oft_env%nprocs>1))CALL oft_abort( &
  'Distributed write requires a parallel file handle','hdf5_write_rst',__FILE__)
!---Remove field if it already exists
CALL hdf5_remove_existing(fh,path)
!---Setup local chunk
dims=rst_info%dim
count=rst_info%count
offset=rst_info%offset
!---Save to file
IF(rst_info%full.OR.(oft_env%nprocs==1))THEN
  IF(fh%has_id)THEN
    !---Create dataset
    CALL h5screate_simple_f(one, dims, filespace, error)
    CALL h5dcreate_f(fh%id, "/"//TRIM(path), H5T_NATIVE_DOUBLE, filespace, dset_id, error)
    !---Write data to file
    IF(hdf5_is_root(fh))CALL h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, rst_info%data, dims, error)
    !---Close HDF5 internal repesentations
    CALL h5sclose_f(filespace, error)
    call h5dclose_f(dset_id, error)
  END IF
ELSE
#ifdef HAVE_PHDF5
  !---Create dataset
  CALL h5screate_simple_f(one, dims, filespace, error)
  CALL h5dcreate_f(fh%id, "/"//TRIM(path), H5T_NATIVE_DOUBLE, filespace, dset_id, error)
  CALL h5sclose_f(filespace, error)
  !---Define local chunk
  CALL h5screate_simple_f(one, count, memspace, error)
  CALL h5dget_space_f(dset_id, filespace, error)
  CALL h5sselect_hyperslab_f(filespace, H5S_SELECT_SET_F, offset, count, error)
  !---Setup parallel I/O
  CALL h5pcreate_f(H5P_DATASET_XFER_F, plist_id, error)
  CALL h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F, error)
  !---Write data to file
  CALL h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, rst_info%data, count, error, &
                  file_space_id=filespace, mem_space_id=memspace, xfer_prp=plist_id)
  !---Close HDF5 internal repesentations
  CALL h5sclose_f(filespace, error)
  CALL h5sclose_f(memspace, error)
  call h5dclose_f(dset_id, error)
  call h5pclose_f(plist_id, error)
#else
#ifdef HAVE_MPI
  !---Serial HDF5: only rank 0 accesses the file (other ranks may not see it yet if it
  !---was just created). Each rank's chunk is sent to rank 0, which writes it.
  IF(hdf5_is_root(fh))THEN
    CALL h5screate_simple_f(one, dims, filespace, error)
    CALL h5dcreate_f(fh%id, "/"//TRIM(path), H5T_NATIVE_DOUBLE, filespace, dset_id, error)
    CALL h5sclose_f(filespace, error)
    ok=hdf5_slab_rw(dset_id,rst_info%offset,rst_info%count,rst_info%data,.TRUE.)
    DO i=1,oft_env%nprocs-1
      CALL hdf5_chunk_recv_hdr(i,chunk_offset,chunk_count)
      IF(chunk_count>0)THEN
        IF(ALLOCATED(chunk))THEN
          IF(SIZE(chunk)<chunk_count)DEALLOCATE(chunk)
        END IF
        IF(.NOT.ALLOCATED(chunk))ALLOCATE(chunk(chunk_count))
        CALL hdf5_chunk_recv_data(i,chunk,chunk_count)
        ok=hdf5_slab_rw(dset_id,chunk_offset,chunk_count,chunk,.TRUE.).AND.ok
      END IF
    END DO
    IF(ALLOCATED(chunk))DEALLOCATE(chunk)
    call h5dclose_f(dset_id, error)
    IF(.NOT.ok)CALL oft_abort('Error writing dataset "'//TRIM(path)//'"','hdf5_write_rst',__FILE__)
  ELSE
    CALL hdf5_chunk_send_hdr(rst_info%offset,rst_info%count)
    IF(rst_info%count>0)CALL hdf5_chunk_send_data(0,rst_info%data,rst_info%count)
  END IF
#else
  CALL oft_abort("Requested distributed write without MPI","hdf5_write_rst",__FILE__)
#endif
#endif
END IF
end subroutine hdf5_write_rst_fh
!------------------------------------------------------------------------------
!> String implementation of \ref oft_io::hdf5_read
!------------------------------------------------------------------------------
subroutine hdf5_read_string(string,filename,path,success,handle)
character(LEN=:), allocatable, intent(inout) :: string !< String to read from file
character(LEN=*), intent(in) :: filename !< Path to file
character(LEN=*), intent(in) :: path !< Variable path in file
logical, optional, intent(out) :: success !< Successful read?
type(hdf5_file), optional, intent(in) :: handle !< Open file handle (optional)
integer(i4) :: i
character(LEN=:), allocatable :: strings(:)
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
    ALLOCATE(character(LEN=SIZE(strings)) :: string)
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
end subroutine hdf5_read_string
!------------------------------------------------------------------------------
!> String implementation of \ref oft_io::hdf5_read
!------------------------------------------------------------------------------
subroutine hdf5_read_strings(strings,filename,path,success,handle)
character(LEN=:), allocatable, intent(inout) :: strings(:) !< String to read from file
character(LEN=*), intent(in) :: filename !< Path to file
character(LEN=*), intent(in) :: path !< Variable path in file
logical, optional, intent(out) :: success !< Successful read?
type(hdf5_file), optional, intent(in) :: handle !< Open file handle (optional)
integer(i4) :: error
integer(i4), parameter :: one=1,zero=0
INTEGER(HSIZE_T) :: space_count,string_size
integer(HID_T) :: dset_id,dspace_id,type_id
INTEGER(HSIZE_T), DIMENSION(1) :: dims
INTEGER(i8) :: sizes(2)
logical :: ok
type(hdf5_file) :: fh
IF(PRESENT(success))success=.FALSE.
CALL hdf5_handle_begin(fh,filename,'hdf5_read_strings',handle,.FALSE.,ok)
IF(ok.AND.hdf5_is_root(fh))THEN
  IF(PRESENT(success))CALL h5eset_auto_f(zero, error)
  ok=.FALSE.
  CALL h5dopen_f(fh%id, "/"//TRIM(path), dset_id, error)
  IF(error==0)THEN
    !---Get string size
    CALL H5Dget_type_f(dset_id, type_id, error)
    IF(error==0)THEN
      CALL H5Tget_size_f(type_id, string_size, error)
      IF(error==0)THEN
        !---Get dataset size
        CALL h5dget_space_f(dset_id, dspace_id, error)
        IF(error==0)THEN
          CALL h5sget_simple_extent_npoints_f(dspace_id, space_count, error)
          IF(error==0)THEN
            dims = space_count
            IF(ALLOCATED(strings))DEALLOCATE(strings)
            ALLOCATE(CHARACTER(LEN=string_size) :: strings(dims(1)))
            call h5dread_f(dset_id, type_id, strings, dims, error)
            ok=(error==0)
            IF(.NOT.ok)DEALLOCATE(strings)
          END IF
          CALL h5sclose_f(dspace_id, error)
        END IF
      END IF
      CALL h5tclose_f(type_id, error)
    END IF
    call h5dclose_f(dset_id, error)
  END IF
  IF(PRESENT(success))CALL h5eset_auto_f(one, error)
END IF
!---Share result with other ranks
IF(fh%parallel)THEN
  CALL hdf5_bcast_l(ok)
  IF(ok)THEN
    IF(hdf5_is_root(fh))sizes=[INT(LEN(strings),8),INT(SIZE(strings),8)]
    CALL hdf5_bcast_i8(sizes,2)
    IF(.NOT.hdf5_is_root(fh))THEN
      IF(ALLOCATED(strings))DEALLOCATE(strings)
      ALLOCATE(CHARACTER(LEN=sizes(1)) :: strings(sizes(2)))
    END IF
    CALL hdf5_bcast_chars(strings,INT(sizes(2),4))
  END IF
END IF
CALL hdf5_handle_end(fh,handle)
IF(PRESENT(success))success=ok
end subroutine hdf5_read_strings
!------------------------------------------------------------------------------
!> real(r8) scalar implementation of \ref oft_io::hdf5_read
!------------------------------------------------------------------------------
subroutine hdf5_read_scalar_r8(val,filename,path,success,handle)
real(r8), intent(out) :: val !< Value to read from file
character(LEN=*), intent(in) :: filename !< Path to file
character(LEN=*), intent(in) :: path !< Variable path in file
logical, optional, intent(out) :: success !< Successful read?
type(hdf5_file), optional, intent(in) :: handle !< Open file handle (optional)
real(r8) :: tmpval(1)
CALL hdf5_read_1d_r8(tmpval,filename,path,success,handle)
val=tmpval(1)
end subroutine hdf5_read_scalar_r8
!------------------------------------------------------------------------------
!> logical scalar implementation of \ref oft_io::hdf5_read
!------------------------------------------------------------------------------
subroutine hdf5_read_scalar_l(val,filename,path,success,handle)
logical, intent(out) :: val !< Value to read from file
character(LEN=*), intent(in) :: filename !< Path to file
character(LEN=*), intent(in) :: path !< Variable path in file
logical, optional, intent(out) :: success !< Successful read?
type(hdf5_file), optional, intent(in) :: handle !< Open file handle (optional)
logical :: success_read
integer(i4) :: tmpval(1)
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
end subroutine hdf5_read_scalar_l
!------------------------------------------------------------------------------
!> integer(i4) scalar implementation of \ref oft_io::hdf5_read
!------------------------------------------------------------------------------
subroutine hdf5_read_scalar_i4(val,filename,path,success,handle)
integer(i4), intent(out) :: val !< Value to read from file
character(LEN=*), intent(in) :: filename !< Path to file
character(LEN=*), intent(in) :: path !< Variable path in file
logical, optional, intent(out) :: success !< Successful read?
type(hdf5_file), optional, intent(in) :: handle !< Open file handle (optional)
integer(i4) :: tmpval(1)
CALL hdf5_read_1d_i4(tmpval,filename,path,success,handle)
val=tmpval(1)
end subroutine hdf5_read_scalar_i4
!------------------------------------------------------------------------------
!> real(r8) 1D array implementation of \ref oft_io::hdf5_read
!------------------------------------------------------------------------------
subroutine hdf5_read_1d_r8(array,filename,path,success,handle)
real(r8), intent(inout) :: array(:) !< Values to read from file
character(LEN=*), intent(in) :: filename !< Path to file
character(LEN=*), intent(in) :: path !< Variable path in file
logical, optional, intent(out) :: success !< Successful read?
type(hdf5_file), optional, intent(in) :: handle !< Open file handle (optional)
integer(i4) :: error
integer(i4), parameter :: one=1,zero=0
integer(HID_T) :: dset_id
INTEGER(HSIZE_T), DIMENSION(1) :: dims
logical :: ok
type(hdf5_file) :: fh
IF(PRESENT(success))success=.FALSE.
CALL hdf5_handle_begin(fh,filename,'hdf5_read_1d_r8',handle,.FALSE.,ok)
IF(ok.AND.hdf5_is_root(fh))THEN
  IF(PRESENT(success))CALL h5eset_auto_f(zero, error)
  CALL h5dopen_f(fh%id, "/"//TRIM(path), dset_id, error)
  ok=(error==0)
  IF(ok)THEN
    dims=SHAPE(array)
    call h5dread_f(dset_id, H5T_NATIVE_DOUBLE, array, dims, error)
    ok=(error==0)
    call h5dclose_f(dset_id, error)
  END IF
  IF(PRESENT(success))CALL h5eset_auto_f(one, error)
END IF
!---Share result with other ranks
IF(fh%parallel)THEN
  CALL hdf5_bcast_l(ok)
  IF(ok)CALL hdf5_bcast_r8(array,SIZE(array))
END IF
CALL hdf5_handle_end(fh,handle)
IF(PRESENT(success))success=ok
end subroutine hdf5_read_1d_r8
!------------------------------------------------------------------------------
!> integer(i4) 1D array implementation of \ref oft_io::hdf5_read
!------------------------------------------------------------------------------
subroutine hdf5_read_1d_i4(array,filename,path,success,handle)
integer(i4), intent(inout) :: array(:) !< Values to read from file
character(LEN=*), intent(in) :: filename !< Path to file
character(LEN=*), intent(in) :: path !< Variable path in file
logical, optional, intent(out) :: success !< Successful read?
type(hdf5_file), optional, intent(in) :: handle !< Open file handle (optional)
integer(i4) :: error
integer(i4), parameter :: one=1,zero=0
integer(HID_T) :: dset_id
INTEGER(HSIZE_T), DIMENSION(1) :: dims
logical :: ok
type(hdf5_file) :: fh
IF(PRESENT(success))success=.FALSE.
CALL hdf5_handle_begin(fh,filename,'hdf5_read_1d_i4',handle,.FALSE.,ok)
IF(ok.AND.hdf5_is_root(fh))THEN
  IF(PRESENT(success))CALL h5eset_auto_f(zero, error)
  CALL h5dopen_f(fh%id, "/"//TRIM(path), dset_id, error)
  ok=(error==0)
  IF(ok)THEN
    dims=SHAPE(array)
    call h5dread_f(dset_id, H5T_NATIVE_INTEGER, array, dims, error)
    ok=(error==0)
    call h5dclose_f(dset_id, error)
  END IF
  IF(PRESENT(success))CALL h5eset_auto_f(one, error)
END IF
!---Share result with other ranks
IF(fh%parallel)THEN
  CALL hdf5_bcast_l(ok)
  IF(ok)CALL hdf5_bcast_i4(array,SIZE(array))
END IF
CALL hdf5_handle_end(fh,handle)
IF(PRESENT(success))success=ok
end subroutine hdf5_read_1d_i4
!------------------------------------------------------------------------------
!> real(r8) 2D array implementation of \ref oft_io::hdf5_write
!------------------------------------------------------------------------------
subroutine hdf5_read_2d_r8(array,filename,path,success,handle)
real(r8), intent(inout) :: array(:,:) !< Values to read from file
character(LEN=*), intent(in) :: filename !< Path to file
character(LEN=*), intent(in) :: path !< Variable path in file
logical, optional, intent(out) :: success !< Successful read?
type(hdf5_file), optional, intent(in) :: handle !< Open file handle (optional)
integer(i4) :: error
integer(i4), parameter :: one=1,zero=0
integer(HID_T) :: dset_id
INTEGER(HSIZE_T), DIMENSION(2) :: dims
logical :: ok
type(hdf5_file) :: fh
IF(PRESENT(success))success=.FALSE.
CALL hdf5_handle_begin(fh,filename,'hdf5_read_2d_r8',handle,.FALSE.,ok)
IF(ok.AND.hdf5_is_root(fh))THEN
  IF(PRESENT(success))CALL h5eset_auto_f(zero, error)
  CALL h5dopen_f(fh%id, "/"//TRIM(path), dset_id, error)
  ok=(error==0)
  IF(ok)THEN
    dims=SHAPE(array)
    call h5dread_f(dset_id, H5T_NATIVE_DOUBLE, array, dims, error)
    ok=(error==0)
    call h5dclose_f(dset_id, error)
  END IF
  IF(PRESENT(success))CALL h5eset_auto_f(one, error)
END IF
!---Share result with other ranks
IF(fh%parallel)THEN
  CALL hdf5_bcast_l(ok)
  IF(ok)CALL hdf5_bcast_r8(array,SIZE(array))
END IF
CALL hdf5_handle_end(fh,handle)
IF(PRESENT(success))success=ok
end subroutine hdf5_read_2d_r8
!------------------------------------------------------------------------------
!> integer(i4) 2D array implementation of \ref oft_io::hdf5_write
!------------------------------------------------------------------------------
subroutine hdf5_read_2d_i4(array,filename,path,success,handle)
integer(i4), intent(inout) :: array(:,:) !< Values to read from file
character(LEN=*), intent(in) :: filename !< Path to file
character(LEN=*), intent(in) :: path !< Variable path in file
logical, optional, intent(out) :: success !< Successful read?
type(hdf5_file), optional, intent(in) :: handle !< Open file handle (optional)
integer(i4) :: error
integer(i4), parameter :: one=1,zero=0
integer(HID_T) :: dset_id
INTEGER(HSIZE_T), DIMENSION(2) :: dims
logical :: ok
type(hdf5_file) :: fh
IF(PRESENT(success))success=.FALSE.
CALL hdf5_handle_begin(fh,filename,'hdf5_read_2d_i4',handle,.FALSE.,ok)
IF(ok.AND.hdf5_is_root(fh))THEN
  IF(PRESENT(success))CALL h5eset_auto_f(zero, error)
  CALL h5dopen_f(fh%id, "/"//TRIM(path), dset_id, error)
  ok=(error==0)
  IF(ok)THEN
    dims=SHAPE(array)
    call h5dread_f(dset_id, H5T_NATIVE_INTEGER, array, dims, error)
    ok=(error==0)
    call h5dclose_f(dset_id, error)
  END IF
  IF(PRESENT(success))CALL h5eset_auto_f(one, error)
END IF
!---Share result with other ranks
IF(fh%parallel)THEN
  CALL hdf5_bcast_l(ok)
  IF(ok)CALL hdf5_bcast_i4(array,SIZE(array))
END IF
CALL hdf5_handle_end(fh,handle)
IF(PRESENT(success))success=ok
end subroutine hdf5_read_2d_i4
!------------------------------------------------------------------------------
!> FE vector implementation of \ref oft_io::hdf5_read
!!
!! Collective: must be called by all ranks. If `handle` is present and the data is
!! distributed (`rst_info%full=.FALSE.`), it must be a parallel handle.
!------------------------------------------------------------------------------
subroutine hdf5_read_rst(rst_info,filename,path,success,handle)
type(hdf5_rst), intent(inout) :: rst_info !< Restart data (structure containing mapping and data holder)
character(*), intent(in) :: filename !< Path to file
character(*), intent(in) :: path !< Variable path in file
logical, optional, intent(out) :: success !< Successful read?
type(hdf5_file), optional, intent(inout) :: handle !< Open file handle (optional)
integer(i4) :: error
logical :: ok
type(hdf5_file) :: fh
IF(PRESENT(success))success=.FALSE.
if(oft_debug_print(2))write(*,'(2X,2A)')'Reading field from restart file: ',TRIM(filename)
IF(PRESENT(handle))THEN
  IF(.NOT.handle%is_open)CALL oft_abort('File handle is not open','hdf5_read_rst',__FILE__)
  ok=hdf5_read_rst_fh(rst_info,path,handle,PRESENT(success))
ELSE
  CALL oft_mpi_barrier(error)
  CALL hdf5_open_file(fh,filename,readonly=.TRUE.,parallel=.TRUE.,success=ok)
  IF(.NOT.ok)THEN
    IF(PRESENT(success))RETURN
    CALL oft_abort('Error opening file: '//TRIM(filename),'hdf5_read_rst',__FILE__)
  END IF
  ok=hdf5_read_rst_fh(rst_info,path,fh,PRESENT(success))
  CALL hdf5_close_file(fh)
END IF
IF(PRESENT(success))success=ok
end subroutine hdf5_read_rst
!------------------------------------------------------------------------------
!> Read FE vector from open file (see \ref oft_io::hdf5_read_rst)
!!
!! @result Was data read successfully? (abort on failure unless `quiet`)
!------------------------------------------------------------------------------
function hdf5_read_rst_fh(rst_info,path,fh,quiet) result(ok)
type(hdf5_rst), intent(inout) :: rst_info !< Restart data (structure containing mapping and data holder)
character(*), intent(in) :: path !< Variable path in file
type(hdf5_file), intent(inout) :: fh !< Open file handle
logical, intent(in) :: quiet !< Return on failure instead of aborting
logical :: ok
integer(i4) :: error
integer(i4), parameter :: one=1,zero=0
integer(HID_T) :: dset_id
integer(HID_T) :: filespace,memspace
integer(HSIZE_T) :: space_count
integer(HSIZE_T), DIMENSION(1) :: count
integer(HSSIZE_T), DIMENSION(1) :: offset
character(LEN=40) :: err_msg
#ifdef HAVE_PHDF5
integer(HID_T) :: plist_id
#else
integer(i4) :: i,chunk_count
integer(i8) :: chunk_offset
real(r8), allocatable, dimension(:) :: chunk
#endif
IF((.NOT.rst_info%full).AND.(.NOT.fh%parallel).AND.(oft_env%nprocs>1))CALL oft_abort( &
  'Distributed read requires a parallel file handle','hdf5_read_rst',__FILE__)
ok=.TRUE.
err_msg='Error reading dataset'
count=rst_info%count
offset=rst_info%offset
IF(quiet)CALL h5eset_auto_f(zero, error)
IF(rst_info%full.OR.(oft_env%nprocs==1))THEN
  !---Read full dataset on root and share with other ranks
  IF(hdf5_is_root(fh))THEN
    ok=hdf5_rst_dset_open(fh%id,path,rst_info%dim,dset_id,err_msg)
    IF(ok)THEN
      CALL h5dread_f(dset_id, H5T_NATIVE_DOUBLE, rst_info%data, count, error)
      ok=(error==0)
      call h5dclose_f(dset_id, error)
    END IF
  END IF
  IF(fh%parallel)THEN
    CALL hdf5_bcast_l(ok)
    IF(ok)CALL hdf5_bcast_r8(rst_info%data,rst_info%count)
  END IF
ELSE
#ifdef HAVE_PHDF5
  ok=hdf5_rst_dset_open(fh%id,path,rst_info%dim,dset_id,err_msg)
  IF(ok)THEN
    !---Define local chunk
    CALL h5screate_simple_f(one, count, memspace, error)
    CALL h5dget_space_f(dset_id, filespace, error)
    CALL h5sselect_hyperslab_f(filespace, H5S_SELECT_SET_F, offset, count, error)
    !---Read data
    CALL h5pcreate_f(H5P_DATASET_XFER_F, plist_id, error)
    CALL h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F, error)
    CALL h5dread_f(dset_id, H5T_NATIVE_DOUBLE, rst_info%data, count, error, &
      file_space_id=filespace, mem_space_id=memspace, xfer_prp=plist_id)
    ok=(error==0)
    !---Close HDF5 internal repesentations
    CALL h5sclose_f(filespace, error)
    CALL h5sclose_f(memspace, error)
    call h5pclose_f(plist_id, error)
    call h5dclose_f(dset_id, error)
  END IF
#else
#ifdef HAVE_MPI
  !---Serial HDF5: only rank 0 accesses the file. Rank 0 reads each rank's chunk and sends it.
  IF(hdf5_is_root(fh))ok=hdf5_rst_dset_open(fh%id,path,rst_info%dim,dset_id,err_msg)
  CALL hdf5_bcast_l(ok)
  IF(ok)THEN
    IF(hdf5_is_root(fh))THEN
      ok=hdf5_slab_rw(dset_id,rst_info%offset,rst_info%count,rst_info%data,.FALSE.)
      DO i=1,oft_env%nprocs-1
        CALL hdf5_chunk_recv_hdr(i,chunk_offset,chunk_count)
        IF(chunk_count>0)THEN
          IF(ALLOCATED(chunk))THEN
            IF(SIZE(chunk)<chunk_count)DEALLOCATE(chunk)
          END IF
          IF(.NOT.ALLOCATED(chunk))ALLOCATE(chunk(chunk_count))
          ok=hdf5_slab_rw(dset_id,chunk_offset,chunk_count,chunk,.FALSE.).AND.ok
          CALL hdf5_chunk_send_data(i,chunk,chunk_count) ! Always send so receiver does not hang
        END IF
      END DO
      IF(ALLOCATED(chunk))DEALLOCATE(chunk)
      call h5dclose_f(dset_id, error)
    ELSE
      CALL hdf5_chunk_send_hdr(rst_info%offset,rst_info%count)
      IF(rst_info%count>0)CALL hdf5_chunk_recv_data(0,rst_info%data,rst_info%count)
    END IF
    CALL hdf5_bcast_l(ok)
  END IF
#else
  ok=.FALSE.
  err_msg='Distributed read without MPI'
#endif
#endif
  ok=oft_mpi_and(ok)
END IF
IF(quiet)CALL h5eset_auto_f(one, error)
IF((.NOT.ok).AND.(.NOT.quiet))CALL oft_abort(TRIM(err_msg)//' "'//TRIM(path)//'" in file ' &
  //TRIM(fh%filename),'hdf5_read_rst',__FILE__)
end function hdf5_read_rst_fh
!------------------------------------------------------------------------------
!> Open dataset for FE vector and check its size
!!
!! @result Was dataset opened successfully (dataset is closed on failure)
!------------------------------------------------------------------------------
function hdf5_rst_dset_open(file_id,path,dim,dset_id,err_msg) result(ok)
integer(HID_T), intent(in) :: file_id !< Open HDF5 file
character(*), intent(in) :: path !< Variable path in file
integer(i8), intent(in) :: dim !< Expected size of dataset
integer(HID_T), intent(out) :: dset_id !< Dataset identifier
character(LEN=*), intent(inout) :: err_msg !< Error message
logical :: ok
integer(i4) :: error
integer(HID_T) :: dspace_id
integer(HSIZE_T) :: space_count
CALL h5dopen_f(file_id, "/"//TRIM(path), dset_id, error)
IF(error/=0)THEN
  err_msg='Error opening dataset'
  ok=.FALSE.
  RETURN
END IF
!---Check size
CALL h5dget_space_f(dset_id, dspace_id, error)
CALL h5sget_simple_extent_npoints_f(dspace_id, space_count, error)
ok=(error==0)
CALL h5sclose_f(dspace_id, error)
IF(.NOT.ok)THEN
  err_msg='Could not read dataset size'
ELSE IF(space_count/=dim)THEN
  err_msg='Dataset size does not match'
  ok=.FALSE.
END IF
IF(.NOT.ok)CALL h5dclose_f(dset_id, error)
end function hdf5_rst_dset_open
!------------------------------------------------------------------------------
!> Write or read a contiguous chunk of a 1D dataset (independent I/O)
!!
!! @result Was the operation successful?
!------------------------------------------------------------------------------
function hdf5_slab_rw(dset_id,offset,count,data,write) result(ok)
integer(HID_T), intent(in) :: dset_id !< Open dataset
integer(i8), intent(in) :: offset !< Offset of chunk in dataset
integer(i4), intent(in) :: count !< Size of chunk
real(r8), intent(inout) :: data(:) !< Chunk data (at least `count` values)
logical, intent(in) :: write !< Write (`.TRUE.`) or read (`.FALSE.`)?
logical :: ok
integer(i4) :: error
integer(i4), parameter :: one=1
integer(HID_T) :: filespace,memspace
integer(HSIZE_T), DIMENSION(1) :: cnt
integer(HSSIZE_T), DIMENSION(1) :: off
ok=.TRUE.
IF(count<=0)RETURN
cnt=count
off=offset
CALL h5screate_simple_f(one, cnt, memspace, error)
CALL h5dget_space_f(dset_id, filespace, error)
CALL h5sselect_hyperslab_f(filespace, H5S_SELECT_SET_F, off, cnt, error)
IF(write)THEN
  CALL h5dwrite_f(dset_id, H5T_NATIVE_DOUBLE, data, cnt, error, &
    file_space_id=filespace, mem_space_id=memspace)
ELSE
  CALL h5dread_f(dset_id, H5T_NATIVE_DOUBLE, data, cnt, error, &
    file_space_id=filespace, mem_space_id=memspace)
END IF
ok=(error==0)
CALL h5sclose_f(filespace, error)
CALL h5sclose_f(memspace, error)
end function hdf5_slab_rw
!------------------------------------------------------------------------------
!> Send location of local chunk of a distributed dataset to rank 0
!------------------------------------------------------------------------------
subroutine hdf5_chunk_send_hdr(offset,count)
integer(i8), intent(in) :: offset !< Offset of chunk in dataset
integer(i4), intent(in) :: count !< Size of chunk
#ifdef HAVE_MPI
integer(i4) :: ierr
integer(i8) :: hdr(2)
hdr=[offset,INT(count,8)]
CALL MPI_Send(hdr,2,OFT_MPI_I8,0,hdf5_chunk_tag,oft_env%comm,ierr)
IF(ierr/=0)CALL oft_abort('Error in MPI_Send','hdf5_chunk_send_hdr',__FILE__)
#endif
end subroutine hdf5_chunk_send_hdr
!------------------------------------------------------------------------------
!> Receive location of chunk of a distributed dataset from rank `src` (on rank 0)
!------------------------------------------------------------------------------
subroutine hdf5_chunk_recv_hdr(src,offset,count)
integer(i4), intent(in) :: src !< Source rank
integer(i8), intent(out) :: offset !< Offset of chunk in dataset
integer(i4), intent(out) :: count !< Size of chunk
integer(i8) :: hdr(2)
#ifdef HAVE_MPI
integer(i4) :: ierr
CALL MPI_Recv(hdr,2,OFT_MPI_I8,src,hdf5_chunk_tag,oft_env%comm,MPI_STATUS_IGNORE,ierr)
IF(ierr/=0)CALL oft_abort('Error in MPI_Recv','hdf5_chunk_recv_hdr',__FILE__)
#else
hdr=0
#endif
offset=hdr(1)
count=INT(hdr(2),4)
end subroutine hdf5_chunk_recv_hdr
!------------------------------------------------------------------------------
!> Send chunk of a distributed dataset to rank `dest`
!------------------------------------------------------------------------------
subroutine hdf5_chunk_send_data(dest,data,count)
integer(i4), intent(in) :: dest !< Destination rank
real(r8), intent(in) :: data(:) !< Chunk data (at least `count` values)
integer(i4), intent(in) :: count !< Size of chunk
#ifdef HAVE_MPI
integer(i4) :: ierr
CALL MPI_Send(data,count,OFT_MPI_R8,dest,hdf5_chunk_tag+1,oft_env%comm,ierr)
IF(ierr/=0)CALL oft_abort('Error in MPI_Send','hdf5_chunk_send_data',__FILE__)
#endif
end subroutine hdf5_chunk_send_data
!------------------------------------------------------------------------------
!> Receive chunk of a distributed dataset from rank `src`
!------------------------------------------------------------------------------
subroutine hdf5_chunk_recv_data(src,data,count)
integer(i4), intent(in) :: src !< Source rank
real(r8), intent(inout) :: data(:) !< Chunk data (at least `count` values)
integer(i4), intent(in) :: count !< Size of chunk
#ifdef HAVE_MPI
integer(i4) :: ierr
CALL MPI_Recv(data,count,OFT_MPI_R8,src,hdf5_chunk_tag+1,oft_env%comm,MPI_STATUS_IGNORE,ierr)
IF(ierr/=0)CALL oft_abort('Error in MPI_Recv','hdf5_chunk_recv_data',__FILE__)
#endif
end subroutine hdf5_chunk_recv_data
!------------------------------------------------------------------------------
!> Deallocate internal storage fields created for HDF5 collective I/O
!------------------------------------------------------------------------------
subroutine hdf5_rst_destroy(self)
type(hdf5_rst), intent(inout) :: self
IF(ASSOCIATED(self%data))DEALLOCATE(self%data)
end subroutine hdf5_rst_destroy
end module oft_io
