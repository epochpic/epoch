! Copyright (C) 2009-2019 University of Warwick
!
! This program is free software: you can redistribute it and/or modify
! it under the terms of the GNU General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.
!
! This program is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU General Public License for more details.
!
! You should have received a copy of the GNU General Public License
! along with this program.  If not, see <http://www.gnu.org/licenses/>.

MODULE utilities

  USE constants
  USE shared_data

  IMPLICIT NONE

  INTERFACE grow_array
    MODULE PROCEDURE grow_real_array, grow_integer_array, grow_logical_array, &
                     grow_string_array, grow_real_array2d, grow_integer_array2d
  END INTERFACE grow_array

  PRIVATE

  PUBLIC :: erf_func
  PUBLIC :: abort_code, grow_array, get_free_lun
  PUBLIC :: find_value_from_table_1d, find_value_from_table_1d_log10
  PUBLIC :: setup_grid_x, setup_grid_y, setup_grid_z

CONTAINS

  SUBROUTINE grow_real_array(array, idx)

    REAL(num), DIMENSION(:), POINTER :: array
    INTEGER, INTENT(IN) :: idx
    REAL(num), DIMENSION(:), ALLOCATABLE :: tmp_array
    INTEGER :: old_size, new_size, i

    old_size = SIZE(array)
    IF (idx <= old_size) RETURN

    ALLOCATE(tmp_array(old_size))
    DO i = 1, old_size
      tmp_array(i) = array(i)
    END DO

    new_size = 2 * old_size
    IF (new_size < idx) THEN
      new_size = idx + 1
    END IF
    DEALLOCATE(array)
    ALLOCATE(array(new_size))

    DO i = 1, old_size
      array(i) = tmp_array(i)
    END DO

    DEALLOCATE(tmp_array)

  END SUBROUTINE grow_real_array



  SUBROUTINE grow_integer_array(array, idx)

    INTEGER, DIMENSION(:), POINTER :: array
    INTEGER, INTENT(IN) :: idx
    INTEGER, DIMENSION(:), ALLOCATABLE :: tmp_array
    INTEGER :: old_size, new_size, i

    old_size = SIZE(array)
    IF (idx <= old_size) RETURN

    ALLOCATE(tmp_array(old_size))
    DO i = 1, old_size
      tmp_array(i) = array(i)
    END DO

    new_size = 2 * old_size
    IF (new_size < idx) THEN
      new_size = idx + 1
    END IF
    DEALLOCATE(array)
    ALLOCATE(array(new_size))

    DO i = 1, old_size
      array(i) = tmp_array(i)
    END DO

    DEALLOCATE(tmp_array)

  END SUBROUTINE grow_integer_array



  SUBROUTINE grow_logical_array(array, idx)

    LOGICAL, DIMENSION(:), POINTER :: array
    INTEGER, INTENT(IN) :: idx
    LOGICAL, DIMENSION(:), ALLOCATABLE :: tmp_array
    INTEGER :: old_size, new_size, i

    old_size = SIZE(array)
    IF (idx <= old_size) RETURN

    ALLOCATE(tmp_array(old_size))
    DO i = 1, old_size
      tmp_array(i) = array(i)
    END DO

    new_size = 2 * old_size
    DEALLOCATE(array)
    ALLOCATE(array(new_size))

    DO i = 1, old_size
      array(i) = tmp_array(i)
    END DO

    DEALLOCATE(tmp_array)

  END SUBROUTINE grow_logical_array



  SUBROUTINE grow_string_array(array, idx)

    CHARACTER(LEN=string_length), DIMENSION(:), POINTER :: array
    INTEGER, INTENT(IN) :: idx
    CHARACTER(LEN=string_length), DIMENSION(:), ALLOCATABLE :: tmp_array
    INTEGER :: old_size, new_size, i

    old_size = SIZE(array)
    IF (idx <= old_size) RETURN

    ALLOCATE(tmp_array(old_size))
    DO i = 1, old_size
      tmp_array(i) = array(i)
    END DO

    new_size = 2 * old_size
    IF (new_size < idx) THEN
      new_size = idx + 1
    END IF
    DEALLOCATE(array)
    ALLOCATE(array(new_size))

    DO i = 1, old_size
      array(i) = tmp_array(i)
    END DO

    DEALLOCATE(tmp_array)

  END SUBROUTINE grow_string_array



  SUBROUTINE grow_real_array2d(array, idx, idy)

    REAL(num), DIMENSION(:,:), POINTER :: array
    INTEGER, INTENT(IN) :: idx, idy
    REAL(num), DIMENSION(:,:), ALLOCATABLE :: tmp_array
    INTEGER :: old_size(2), new_size(2), i, j, idxy, idir

    old_size = SHAPE(array)
    IF (idx /= old_size(1)) THEN
      IF (idy /= old_size(2)) THEN
        PRINT*, '*** ERROR ***'
        PRINT*, 'grow_real_array2d can only grow an array in one dimension'
        RETURN
      END IF
      idir = 1
      idxy = idx
    ELSE
      idir = 2
      idxy = idy
    END IF

    IF (idxy <= old_size(idir)) RETURN

    new_size = old_size
    ALLOCATE(tmp_array(old_size(1),old_size(2)))
    DO j = 1, old_size(2)
    DO i = 1, old_size(1)
      tmp_array(i,j) = array(i,j)
    END DO
    END DO

    new_size(idir) = 2 * old_size(idir)
    IF (new_size(idir) < idxy) THEN
      new_size(idir) = idxy + 1
    END IF
    DEALLOCATE(array)
    ALLOCATE(array(new_size(1),new_size(2)))

    DO j = 1, old_size(2)
    DO i = 1, old_size(1)
      array(i,j) = tmp_array(i,j)
    END DO
    END DO

    DEALLOCATE(tmp_array)

  END SUBROUTINE grow_real_array2d



  SUBROUTINE grow_integer_array2d(array, idx, idy)

    INTEGER, DIMENSION(:,:), POINTER :: array
    INTEGER, INTENT(IN) :: idx, idy
    INTEGER, DIMENSION(:,:), ALLOCATABLE :: tmp_array
    INTEGER :: old_size(2), new_size(2), i, j, idxy, idir

    old_size = SHAPE(array)
    IF (idx /= old_size(1)) THEN
      IF (idy /= old_size(2)) THEN
        PRINT*, '*** ERROR ***'
        PRINT*, 'grow_integer_array2d can only grow an array in one dimension'
        RETURN
      END IF
      idir = 1
      idxy = idx
    ELSE
      idir = 2
      idxy = idy
    END IF

    IF (idxy <= old_size(idir)) RETURN

    new_size = old_size
    ALLOCATE(tmp_array(old_size(1),old_size(2)))
    DO j = 1, old_size(2)
    DO i = 1, old_size(1)
      tmp_array(i,j) = array(i,j)
    END DO
    END DO

    new_size(idir) = 2 * old_size(idir)
    IF (new_size(idir) < idxy) THEN
      new_size(idir) = idxy + 1
    END IF
    DEALLOCATE(array)
    ALLOCATE(array(new_size(1),new_size(2)))

    DO j = 1, old_size(2)
    DO i = 1, old_size(1)
      array(i,j) = tmp_array(i,j)
    END DO
    END DO

    DEALLOCATE(tmp_array)

  END SUBROUTINE grow_integer_array2d



  SUBROUTINE abort_code(errcode)

    USE mpi

    INTEGER, INTENT(IN) :: errcode
    INTEGER :: i, newcode, ierr

    ! Translate error code bitmask into 0-255 range.
    ! Only the lowest bit is kept
    newcode = errcode
    DO i = 0, 255
      IF (newcode == 0) THEN
        newcode = i
        EXIT
      END IF
      newcode = newcode / 2
    END DO

    CALL MPI_ABORT(MPI_COMM_WORLD, newcode, ierr)

  END SUBROUTINE abort_code



  !----------------------------------------------------------------------------
  ! Approximation to ERF from Abramowitz and Stegun
  ! "Handbook Of Mathematical Functions" - 7.1.28
  ! Should be accurate to a few parts in 10^7
  !----------------------------------------------------------------------------

  FUNCTION erf_func(val)

   REAL(num), INTENT(IN) :: val
   REAL(num), PARAMETER :: a1 = 0.0705230784_num
   REAL(num), PARAMETER :: a2 = 0.0422820123_num
   REAL(num), PARAMETER :: a3 = 0.0092705272_num
   REAL(num), PARAMETER :: a4 = 0.0001520143_num
   REAL(num), PARAMETER :: a5 = 0.0002765672_num
   REAL(num), PARAMETER :: a6 = 0.0000430638_num
   REAL(num), PARAMETER :: unity = 1.0_num
   REAL(num) :: y, denom
   REAL(num) :: erf_func

   y = ABS(val)
   denom = unity + y * (a1 + y * (a2 + y * (a3 + y * (a4 + y * (a5 + y * a6)))))

   ! Use ERF(-ABS(X)) = -ERF(ABS(X))
   erf_func = SIGN(unity - unity / denom**16, val)

  END FUNCTION erf_func



  FUNCTION get_free_lun()

    ! This subroutine simply cycles round until it finds a free lun between
    ! min_lun and max_lun
    INTEGER :: get_free_lun
    INTEGER :: lun
    INTEGER, PARAMETER :: min_lun = 10, max_lun = 20
    LOGICAL :: is_open

    is_open = .TRUE.

    lun = min_lun
    DO
      INQUIRE(unit=lun, opened=is_open)
      IF (.NOT. is_open) EXIT
      lun = lun+1
      IF (lun > max_lun) THEN
        WRITE(*,*) '*** ERROR ***'
        WRITE(*,*) 'Unable to open lun for input deck read'
        CALL abort_code(c_err_io_error)
      END IF
    END DO

    get_free_lun = lun

  END FUNCTION get_free_lun



  SUBROUTINE setup_grid_x

    INTEGER :: iproc
    REAL(num) :: boundary_shift, hdx

    ! Setup local grid
    x(1-ng:nx+ng) = x_global(nx_global_min-ng:nx_global_max+ng)
    xb(1-ng:nx+ng) = xb_global(nx_global_min-ng:nx_global_max+ng)

    DO iproc = 0, nprocx-1
      x_grid_mins(iproc) = x_global(cell_x_min(iproc+1))
      x_grid_maxs(iproc) = x_global(cell_x_max(iproc+1))
    END DO

    x_grid_min_local = x_grid_mins(x_coords)
    x_grid_max_local = x_grid_maxs(x_coords)

    hdx = 0.5_num * dx
    x_min_local = x_grid_min_local - hdx
    x_max_local = x_global(cell_x_max(x_coords+1)+1) - hdx

    x_min_local = x_min_local + cpml_x_min_offset * dx
    x_max_local = x_max_local - cpml_x_max_offset * dx

    boundary_shift = REAL((1 + png + cpml_thickness) / 2, num)
    x_min_outer = x_min - boundary_shift * dx
    x_max_outer = x_max + boundary_shift * dx

    dir_d(1) = dx
    dir_min(1) = x_min
    dir_max(1) = x_max
    dir_grid_min(1) = x_grid_min
    dir_grid_max(1) = x_grid_max
    dir_min_local(1) = x_min_local
    dir_max_local(1) = x_max_local

  END SUBROUTINE setup_grid_x



  SUBROUTINE setup_grid_y

    INTEGER :: iproc
    REAL(num) :: boundary_shift, hdy

    ! Setup local grid
    y(1-ng:ny+ng) = y_global(ny_global_min-ng:ny_global_max+ng)
    yb(1-ng:ny+ng) = yb_global(ny_global_min-ng:ny_global_max+ng)

    DO iproc = 0, nprocy-1
      y_grid_mins(iproc) = y_global(cell_y_min(iproc+1))
      y_grid_maxs(iproc) = y_global(cell_y_max(iproc+1))
    END DO

    y_grid_min_local = y_grid_mins(y_coords)
    y_grid_max_local = y_grid_maxs(y_coords)

    hdy = 0.5_num * dy
    y_min_local = y_grid_min_local - hdy
    y_max_local = y_global(cell_y_max(y_coords+1)+1) - hdy

    y_min_local = y_min_local + cpml_y_min_offset * dy
    y_max_local = y_max_local - cpml_y_max_offset * dy

    boundary_shift = REAL((1 + png + cpml_thickness) / 2, num)
    y_min_outer = y_min - boundary_shift * dy
    y_max_outer = y_max + boundary_shift * dy

    dir_d(2) = dy
    dir_min(2) = y_min
    dir_max(2) = y_max
    dir_grid_min(2) = y_grid_min
    dir_grid_max(2) = y_grid_max
    dir_min_local(2) = y_min_local
    dir_max_local(2) = y_max_local

  END SUBROUTINE setup_grid_y



  SUBROUTINE setup_grid_z

    INTEGER :: iproc
    REAL(num) :: boundary_shift, hdz

    ! Setup local grid
    z(1-ng:nz+ng) = z_global(nz_global_min-ng:nz_global_max+ng)
    zb(1-ng:nz+ng) = zb_global(nz_global_min-ng:nz_global_max+ng)

    DO iproc = 0, nprocz-1
      z_grid_mins(iproc) = z_global(cell_z_min(iproc+1))
      z_grid_maxs(iproc) = z_global(cell_z_max(iproc+1))
    END DO

    z_grid_min_local = z_grid_mins(z_coords)
    z_grid_max_local = z_grid_maxs(z_coords)

    hdz = 0.5_num * dz
    z_min_local = z_grid_min_local - hdz
    z_max_local = z_global(cell_z_max(z_coords+1)+1) - hdz

    z_min_local = z_min_local + cpml_z_min_offset * dz
    z_max_local = z_max_local - cpml_z_max_offset * dz

    boundary_shift = REAL((1 + png + cpml_thickness) / 2, num)
    z_min_outer = z_min - boundary_shift * dz
    z_max_outer = z_max + boundary_shift * dz

    dir_d(3) = dz
    dir_min(3) = z_min
    dir_max(3) = z_max
    dir_grid_min(3) = z_grid_min
    dir_grid_max(3) = z_grid_max
    dir_min_local(3) = z_min_local
    dir_max_local(3) = z_max_local

  END SUBROUTINE setup_grid_z



  !----------------------------------------------------------------------------
  ! Linearly interpolate a table of values(x) at x = x_in. The x array must be
  ! in strictly increasing order. If x_in lies outside the table, the value at
  ! the nearest end of the table is returned and a warning is printed once.
  !
  ! state        Optional. Remembers the interval found by the last call, so
  !              the next search can start there. It is only used as a hint,
  !              so one state may be shared between tables.
  ! reuse_value  Optional, default .FALSE.. If .TRUE., and x_in equals the
  !              x_in of the last call with this state (to a relative
  !              tolerance of 1e-10), return the last value without a search.
  !              Only set this if the state is only ever used with one table.
  !              Ignored if state is absent.
  ! warning      Optional flag owned by the caller. The out-of-range warning
  !              is printed only if it is .TRUE., and it is then set to
  !              .FALSE.. If absent, a flag shared by all such calls is used.
  ! warning_text Optional description of the lookup, printed in the warning.
  !----------------------------------------------------------------------------

  FUNCTION find_value_from_table_1d(x_in, nx, x, values, state, reuse_value, &
      warning, warning_text)

    REAL(num) :: find_value_from_table_1d
    REAL(num), INTENT(IN) :: x_in
    INTEGER, INTENT(IN) :: nx
    REAL(num), INTENT(IN) :: x(:), values(:)
    TYPE(interpolation_state), INTENT(INOUT), OPTIONAL :: state
    LOGICAL, INTENT(IN), OPTIONAL :: reuse_value
    LOGICAL, INTENT(INOUT), OPTIONAL :: warning
    CHARACTER(LEN=*), INTENT(IN), OPTIONAL :: warning_text
    LOGICAL, SAVE :: default_warning = .TRUE.
    LOGICAL :: reuse
    REAL(num) :: fx, value_interp
    INTEGER :: i1, i2, im

    reuse = .FALSE.
    IF (PRESENT(reuse_value)) reuse = reuse_value

    IF (PRESENT(state) .AND. reuse) THEN
      ! Compare without dividing by x_in: state%x starts at HUGE, so
      ! (state%x - x_in) / x_in would overflow
      IF (ABS(state%x - x_in) < 1e-10_num * ABS(x_in)) THEN
        find_value_from_table_1d = state%val1d
        RETURN
      END IF
    END IF

    IF (nx < 2) THEN
      find_value_from_table_1d = values(1)
      RETURN
    END IF

    IF (x_in >= x(1) .AND. x_in <= x(nx)) THEN
      ! Find i1 with x(i1) <= x_in <= x(i1+1). First try the interval found
      ! by the last call and its neighbours
      i1 = 0
      IF (PRESENT(state)) THEN
        IF (in_table_interval(state%ix1, x_in, nx, x)) THEN
          i1 = state%ix1
        ELSE IF (in_table_interval(state%ix1 + 1, x_in, nx, x)) THEN
          i1 = state%ix1 + 1
        ELSE IF (in_table_interval(state%ix1 - 1, x_in, nx, x)) THEN
          i1 = state%ix1 - 1
        END IF
      END IF

      IF (i1 == 0) THEN
        ! Bisection, keeping x(i1) <= x_in <= x(i2)
        i1 = 1
        i2 = nx
        DO WHILE (i2 - i1 > 1)
          im = (i1 + i2) / 2
          IF (x(im) <= x_in) THEN
            i1 = im
          ELSE
            i2 = im
          END IF
        END DO
      END IF

      fx = (x_in - x(i1)) / (x(i1+1) - x(i1))
    ELSE
      IF (PRESENT(warning)) THEN
        IF (warning .AND. rank == 0) THEN
          CALL table_range_warning(warning_text)
          warning = .FALSE.
        END IF
      ELSE IF (default_warning .AND. rank == 0) THEN
        CALL table_range_warning(warning_text)
        default_warning = .FALSE.
      END IF

      ! Truncate to the value at the nearest end of the table
      IF (x_in > x(nx)) THEN
        i1 = nx - 1
        fx = 1.0_num
      ELSE
        i1 = 1
        fx = 0.0_num
      END IF
    END IF

    value_interp = (1.0_num - fx) * values(i1) + fx * values(i1+1)
    find_value_from_table_1d = value_interp

    IF (PRESENT(state)) THEN
      state%x = x_in
      state%val1d = value_interp
      state%ix1 = i1
      state%ix2 = i1 + 1
    END IF

  END FUNCTION find_value_from_table_1d



  ! As find_value_from_table_1d, for a table that holds log10(x) and
  ! log10(values). x_in and the result are not logarithms

  FUNCTION find_value_from_table_1d_log10(x_in, nx, x, values, warning, &
      warning_text)

    REAL(num) :: find_value_from_table_1d_log10
    REAL(num), INTENT(IN) :: x_in
    INTEGER, INTENT(IN) :: nx
    REAL(num), INTENT(IN) :: x(:), values(:)
    LOGICAL, INTENT(INOUT), OPTIONAL :: warning
    CHARACTER(LEN=*), INTENT(IN), OPTIONAL :: warning_text

    find_value_from_table_1d_log10 = 10.0_num**find_value_from_table_1d( &
        LOG10(MAX(x_in, c_tiny)), nx, x, values, warning=warning, &
        warning_text=warning_text)

  END FUNCTION find_value_from_table_1d_log10



  ! True if x(i) <= x_in <= x(i+1), and false if i is not a valid interval

  FUNCTION in_table_interval(i, x_in, nx, x)

    LOGICAL :: in_table_interval
    INTEGER, INTENT(IN) :: i, nx
    REAL(num), INTENT(IN) :: x_in
    REAL(num), INTENT(IN) :: x(:)

    in_table_interval = .FALSE.
    IF (i < 1 .OR. i >= nx) RETURN
    in_table_interval = (x(i) <= x_in .AND. x_in <= x(i+1))

  END FUNCTION in_table_interval



  SUBROUTINE table_range_warning(warning_text)

    CHARACTER(LEN=*), INTENT(IN), OPTIONAL :: warning_text

    PRINT*,'*** WARNING ***'
    IF (PRESENT(warning_text)) THEN
      PRINT*,warning_text
    ELSE
      PRINT*,'Argument to "find_value_from_table_1d" outside the range ', &
          'of the table.'
    END IF
    PRINT*,'Using the value at the end of the table. No more warnings will ', &
        'be issued.'

  END SUBROUTINE table_range_warning

END MODULE utilities
