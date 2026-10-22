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

MODULE iterators

  USE particle_pointer_advance
  USE partlist
  USE particle_id_hash_mod
  USE photons
#ifdef SPIN
  USE spin, ONLY: spin_rest_to_lab, photon_pol_cartesian
#endif

  IMPLICIT NONE

  SAVE

  TYPE(particle_species), POINTER :: current_species

CONTAINS

  ! iterator for particle positions
  FUNCTION it_output_position(array, npoint_it, start, direction, param)

    REAL(num) :: it_output_position
    REAL(num), DIMENSION(:), INTENT(OUT) :: array
    INTEGER, INTENT(INOUT) :: npoint_it
    LOGICAL, INTENT(IN) :: start
    INTEGER, INTENT(IN) :: direction
    INTEGER, INTENT(IN), OPTIONAL :: param
    TYPE(particle), POINTER, SAVE :: cur
    TYPE(particle_list), POINTER, SAVE :: current_list
    INTEGER :: part_count
    REAL(num) :: window_shift

    IF (start)  THEN
      CALL start_particle_list(current_species, current_list, cur)
    END IF

    IF (use_offset_grid .AND. direction == c_dir_x) THEN
      window_shift = window_offset
    ELSE
      window_shift = 0.0_num
    END IF

    part_count = 0
    DO WHILE (ASSOCIATED(current_list) .AND. (part_count < npoint_it))
      DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
        part_count = part_count + 1
        array(part_count) = cur%part_pos(direction) - window_shift
        cur => cur%next
      END DO
      ! If the current partlist is exhausted, switch to the next one
      IF (.NOT. ASSOCIATED(cur)) CALL advance_particle_list(current_list, cur)
    END DO
    npoint_it = part_count

    it_output_position = 0

  END FUNCTION it_output_position



  FUNCTION it_output_real(array, npoint_it, start, param)

    REAL(num) :: it_output_real
    REAL(num), DIMENSION(:), INTENT(OUT) :: array
    INTEGER, INTENT(INOUT) :: npoint_it
    LOGICAL, INTENT(IN) :: start
    INTEGER, INTENT(IN), OPTIONAL :: param
    TYPE(particle), POINTER, SAVE :: cur
    TYPE(particle_list), POINTER, SAVE :: current_list
    INTEGER :: part_count, ndim
    REAL(num) :: part_m, part_mc, part_mcc, part_mc2, gamma_mass, csqr, charge
#ifdef PHOTONS
    REAL(num) :: part_e, dir_x, dir_y, dir_z, norm, part_x, part_y, gamma_rel
    REAL(num) :: part_ux, part_uy, part_uz
#endif
#ifdef SPIN
    REAL(num) :: vec(3)
#endif

    IF (start)  THEN
      CALL start_particle_list(current_species, current_list, cur)
    END IF

    part_count = 0
    csqr = c**2
    charge = current_species%charge
    part_m   = current_species%mass
    part_mc  = part_m * c
    part_mc2 = part_mc**2
    part_mcc = part_m * c**2

    DO WHILE (ASSOCIATED(current_list) .AND. (part_count < npoint_it))
      SELECT CASE (param)
#ifndef PER_SPECIES_WEIGHT
      CASE (c_dump_part_weight) ! particle weight
        DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
          part_count = part_count + 1
          array(part_count) = cur%weight
          cur => cur%next
        END DO
#endif

      CASE (c_dump_part_px)
        ndim = 1
        DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
          part_count = part_count + 1
          array(part_count) = cur%part_p(ndim)
          cur => cur%next
        END DO

      CASE (c_dump_part_py)
        ndim = 2
        DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
          part_count = part_count + 1
          array(part_count) = cur%part_p(ndim)
          cur => cur%next
        END DO

      CASE (c_dump_part_pz)
        ndim = 3
        DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
          part_count = part_count + 1
          array(part_count) = cur%part_p(ndim)
          cur => cur%next
        END DO

      CASE (c_dump_part_vx)
        ndim = 1
#if defined(PHOTONS) || defined(BREMSSTRAHLUNG)
        IF (current_species%species_type /= c_species_id_photon) THEN
#endif
          DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
            part_count = part_count + 1
#ifdef PER_PARTICLE_CHARGE_MASS
            part_mc2 = (cur%mass * c)**2
#endif
            gamma_mass = SQRT(SUM(cur%part_p**2) + part_mc2) / c
            array(part_count) = cur%part_p(ndim) / gamma_mass
            cur => cur%next
          END DO
#if defined(PHOTONS) || defined(BREMSSTRAHLUNG)
        ELSE
          DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
            part_count = part_count + 1
            array(part_count) = cur%part_p(ndim) * csqr / cur%particle_energy
            cur => cur%next
          END DO
        END IF
#endif

      CASE (c_dump_part_vy)
        ndim = 2
#if defined(PHOTONS) || defined(BREMSSTRAHLUNG)
        IF (current_species%species_type /= c_species_id_photon) THEN
#endif
          DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
            part_count = part_count + 1
#ifdef PER_PARTICLE_CHARGE_MASS
            part_mc2 = (cur%mass * c)**2
#endif
            gamma_mass = SQRT(SUM(cur%part_p**2) + part_mc2) / c
            array(part_count) = cur%part_p(ndim) / gamma_mass
            cur => cur%next
          END DO
#if defined(PHOTONS) || defined(BREMSSTRAHLUNG)
        ELSE
          DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
            part_count = part_count + 1
            array(part_count) = cur%part_p(ndim) * csqr / cur%particle_energy
            cur => cur%next
          END DO
        END IF
#endif

      CASE (c_dump_part_vz)
        ndim = 3
#if defined(PHOTONS) || defined(BREMSSTRAHLUNG)
        IF (current_species%species_type /= c_species_id_photon) THEN
#endif
          DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
            part_count = part_count + 1
#ifdef PER_PARTICLE_CHARGE_MASS
            part_mc2 = (cur%mass * c)**2
#endif
            gamma_mass = SQRT(SUM(cur%part_p**2) + part_mc2) / c
            array(part_count) = cur%part_p(ndim) / gamma_mass
            cur => cur%next
          END DO
#if defined(PHOTONS) || defined(BREMSSTRAHLUNG)
        ELSE
          DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
            part_count = part_count + 1
            array(part_count) = cur%part_p(ndim) * csqr / cur%particle_energy
            cur => cur%next
          END DO
        END IF
#endif

      CASE (c_dump_part_charge)
        DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
          part_count = part_count + 1
#ifdef PER_PARTICLE_CHARGE_MASS
          array(part_count) = cur%charge
#else
          array(part_count) = charge
#endif
          cur => cur%next
        END DO

      CASE (c_dump_part_mass)
        DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
          part_count = part_count + 1
#ifdef PER_PARTICLE_CHARGE_MASS
          array(part_count) = cur%mass
#else
          array(part_count) = part_m
#endif
          cur => cur%next
        END DO

      CASE (c_dump_part_ek)
        IF (current_species%species_type /= c_species_id_photon) THEN
          DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
            part_count = part_count + 1
#ifdef PER_PARTICLE_CHARGE_MASS
            part_m   = cur%mass
            part_mcc = part_m * c**2
            part_mc2 = (part_m * c)**2
#endif
            array(part_count) = &
                c * SQRT(SUM(cur%part_p**2) + part_mc2) - part_mcc
            cur => cur%next
          END DO
#if defined(PHOTONS) || defined(BREMSSTRAHLUNG)
        ELSE
          DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
            part_count = part_count + 1
            array(part_count) = cur%particle_energy
            cur => cur%next
          END DO
#endif
        END IF

      CASE (c_dump_part_gamma)
        DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
          part_count = part_count + 1
#ifdef PER_PARTICLE_CHARGE_MASS
          part_mc = cur%mass * c
#endif
          array(part_count) = SQRT(SUM((cur%part_p/part_mc)**2) + 1.0_num)
          cur => cur%next
        END DO

      CASE (c_dump_part_rel_mass)
        DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
          part_count = part_count + 1
#ifdef PER_PARTICLE_CHARGE_MASS
          part_m  = cur%mass
          part_mc = part_m * c
#endif
          array(part_count) = &
              part_m * SQRT(SUM((cur%part_p/part_mc)**2) + 1.0_num)
          cur => cur%next
        END DO

#ifdef WORK_DONE_INTEGRATED
      CASE (c_dump_part_work_x)
        DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
          part_count = part_count + 1
          array(part_count) = cur%work_x
          cur => cur%next
        END DO
      CASE (c_dump_part_work_y)
        DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
          part_count = part_count + 1
          array(part_count) = cur%work_y
          cur => cur%next
        END DO
      CASE (c_dump_part_work_z)
        DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
          part_count = part_count + 1
          array(part_count) = cur%work_z
          cur => cur%next
        END DO
      CASE (c_dump_part_work_x_total)
        DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
          part_count = part_count + 1
          array(part_count) = cur%work_x_total
          cur => cur%next
        END DO
      CASE (c_dump_part_work_y_total)
        DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
          part_count = part_count + 1
          array(part_count) = cur%work_y_total
          cur => cur%next
        END DO
      CASE (c_dump_part_work_z_total)
        DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
          part_count = part_count + 1
          array(part_count) = cur%work_z_total
          cur => cur%next
        END DO
#endif

#ifdef TRANSITION_RATES
      CASE (c_dump_part_rate_fi)
        DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
          part_count = part_count + 1
          array(part_count) = cur%rate_fi
          cur => cur%next
        END DO
      CASE (c_dump_part_rate_ci)
        DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
          part_count = part_count + 1
          array(part_count) = cur%rate_ci
          cur => cur%next
        END DO
      CASE (c_dump_part_rate_dr)
        DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
          part_count = part_count + 1
          array(part_count) = cur%rate_dr
          cur => cur%next
        END DO
      CASE (c_dump_part_rate_rr)
        DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
          part_count = part_count + 1
          array(part_count) = cur%rate_rr
          cur => cur%next
        END DO
      CASE (c_dump_part_rate_3br)
        DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
          part_count = part_count + 1
          array(part_count) = cur%rate_3br
          cur => cur%next
        END DO
#endif

#ifdef PHOTONS
      CASE (c_dump_part_opdepth)
        DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
          part_count = part_count + 1
          array(part_count) = cur%optical_depth
          cur => cur%next
        END DO
      CASE (c_dump_part_qed_chi)
        IF (current_species%species_type == c_species_id_photon) THEN
          DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
            part_x = cur%part_pos(1) - x_grid_min_local
            part_y = cur%part_pos(2) - y_grid_min_local
            norm  = c / cur%particle_energy
            dir_x = cur%part_p(1) * norm
            dir_y = cur%part_p(2) * norm
            dir_z = cur%part_p(3) * norm
            part_e  = cur%particle_energy / m0 / c**2
            part_count = part_count + 1
            array(part_count) = calculate_chi(part_x, part_y, &
                dir_x, dir_y, dir_z, part_e)
            cur => cur%next
          END DO
        ELSE IF (current_species%species_type == c_species_id_electron .OR. &
            current_species%species_type == c_species_id_positron) THEN
          DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
            part_x = cur%part_pos(1) - x_grid_min_local
            part_y = cur%part_pos(2) - y_grid_min_local
            part_ux = cur%part_p(1) / mc0
            part_uy = cur%part_p(2) / mc0
            part_uz = cur%part_p(3) / mc0
            gamma_rel = SQRT(part_ux**2 + part_uy**2 + part_uz**2 + 1.0_num)
            part_count = part_count + 1
            array(part_count) = calculate_eta(part_x, part_y,part_ux, part_uy, &
                part_uz, gamma_rel)
            cur => cur%next
          END DO
        ELSE
          DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
            part_count = part_count + 1
            array(part_count) = 0.0_num
            cur => cur%next
          END DO
        END IF
#endif

#if defined(PHOTONS) || defined(BREMSSTRAHLUNG)
      CASE (c_dump_part_qed_energy)
        DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
          part_count = part_count + 1
          array(part_count) = cur%particle_energy
          cur => cur%next
        END DO
#endif

#if defined(PHOTONS) && defined(TRIDENT_PHOTONS)
      CASE (c_dump_part_opdepth_tri)
        DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
          part_count = part_count + 1
          array(part_count) = cur%optical_depth_tri
          cur => cur%next
        END DO
#endif

#ifdef BREMSSTRAHLUNG
      CASE (c_dump_part_opdepth_brem)
        DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
          part_count = part_count + 1
          array(part_count) = cur%optical_depth_bremsstrahlung
          cur => cur%next
        END DO
#endif

#if defined(BREMSSTRAHLUNG) && defined(BREM_TRIDENT)
      CASE (c_dump_part_dep_brem_tri)
        DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
          part_count = part_count + 1
          array(part_count) = cur%optical_depth_brem_tri
          cur => cur%next
        END DO
#endif

#if defined(BREMSSTRAHLUNG) && defined(BREM_MUON)
      CASE (c_dump_part_opdep_bh_mu)
        DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
          part_count = part_count + 1
          array(part_count) = cur%optical_depth_brem_muon
          cur => cur%next
        END DO
#endif

#ifdef SPIN
      ! Lab frame: the spin four-vector of a lepton (spatial part) or the
      ! Cartesian polarisation vector of a photon (spin.F90)
      CASE (c_dump_part_spin_x, c_dump_part_spin_y, c_dump_part_spin_z)
        ndim = param - c_dump_part_spin_x + 1
#if defined(PHOTONS) || defined(BREMSSTRAHLUNG)
        IF (current_species%species_type == c_species_id_photon) THEN
          DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
            part_count = part_count + 1
            vec = photon_pol_cartesian(cur%part_p, cur%spin)
            array(part_count) = vec(ndim)
            cur => cur%next
          END DO
        ELSE
#endif
          DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
            part_count = part_count + 1
#ifdef PER_PARTICLE_CHARGE_MASS
            part_mc = cur%mass * c
#endif
            IF (part_mc > 0.0_num) THEN
              vec = spin_rest_to_lab(cur%spin, cur%part_p / part_mc)
            ELSE
              vec = cur%spin
            END IF
            array(part_count) = vec(ndim)
            cur => cur%next
          END DO
#if defined(PHOTONS) || defined(BREMSSTRAHLUNG)
        END IF
#endif

      ! The stored vector: rest-frame spin, or Stokes vector on the
      ! photon's reference axes
      CASE (c_dump_part_spin_x_rf, c_dump_part_spin_y_rf, &
          c_dump_part_spin_z_rf)
        ndim = param - c_dump_part_spin_x_rf + 1
        DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
          part_count = part_count + 1
          array(part_count) = cur%spin(ndim)
          cur => cur%next
        END DO
#endif
      END SELECT
      ! If the current partlist is exhausted, switch to the next one
      IF (.NOT. ASSOCIATED(cur)) CALL advance_particle_list(current_list, cur)
    END DO
    npoint_it = part_count

    it_output_real = 0

  END FUNCTION it_output_real



#if defined(PARTICLE_ID4) || defined(PARTICLE_DEBUG)
  FUNCTION it_output_integer4(array, npoint_it, start, param)

    INTEGER(i4) :: it_output_integer4
    INTEGER(i4), DIMENSION(:), INTENT(OUT) :: array
    INTEGER, INTENT(INOUT) :: npoint_it
    LOGICAL, INTENT(IN) :: start
    INTEGER, INTENT(IN), OPTIONAL :: param
    TYPE(particle), POINTER, SAVE :: cur
    TYPE(particle_list), POINTER, SAVE :: current_list
    INTEGER :: part_count

    IF (start)  THEN
      CALL start_particle_list(current_species, current_list, cur)
#if defined(PARTICLE_ID4)
      IF (param == c_dump_part_id) THEN
        gpi_call_site = c_gpi_iter_i4_start
        CALL generate_particle_ids(current_list)
      END IF
#endif
    END IF

    part_count = 0
    DO WHILE (ASSOCIATED(current_list) .AND. (part_count < npoint_it))
      SELECT CASE (param)
#ifdef PARTICLE_DEBUG
      CASE (c_dump_part_proc)
        DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
          part_count = part_count + 1
          array(part_count) = cur%processor
          IF (cur%processor >= nproc) PRINT *, 'Bad Processor'
          cur => cur%next
        END DO

      CASE (c_dump_part_proc0)
        DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
          part_count = part_count + 1
          array(part_count) = cur%processor_at_t0
          IF (cur%processor >= nproc) PRINT *, 'Bad Processor'
          cur => cur%next
        END DO
#endif
#if defined(PARTICLE_ID4)
      CASE (c_dump_part_id)
        DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
          part_count = part_count + 1
          array(part_count) = cur%id
          cur => cur%next
        END DO
#endif
      END SELECT
      ! If the current partlist is exhausted, switch to the next one
      IF (.NOT. ASSOCIATED(cur)) THEN
        CALL advance_particle_list(current_list, cur)
#if defined(PARTICLE_ID4)
        IF (param == c_dump_part_id .AND. ASSOCIATED(current_list)) THEN
          gpi_call_site = c_gpi_iter_i4_advance
          CALL generate_particle_ids(current_list)
        END IF
#endif
      END IF
    END DO
    npoint_it = part_count

    it_output_integer4 = 0

  END FUNCTION it_output_integer4
#endif



  FUNCTION it_output_integer8(array, npoint_it, start, param)

    INTEGER(i8) :: it_output_integer8
    INTEGER(i8), DIMENSION(:), INTENT(OUT) :: array
    INTEGER, INTENT(INOUT) :: npoint_it
    LOGICAL, INTENT(IN) :: start
    INTEGER, INTENT(IN), OPTIONAL :: param
    TYPE(particle), POINTER, SAVE :: cur
    TYPE(particle_list), POINTER, SAVE :: current_list
    INTEGER :: part_count

    IF (start)  THEN
      CALL start_particle_list(current_species, current_list, cur)
#if defined(PARTICLE_ID) || defined(PARTICLE_ID4)
      gpi_call_site = c_gpi_iter_i8_start
#endif
      CALL generate_particle_ids(current_list)
    END IF

    part_count = 0
    DO WHILE (ASSOCIATED(current_list) .AND. (part_count < npoint_it))
      SELECT CASE (param)
#ifdef PARTICLE_ID
      CASE (c_dump_part_id) ! particle weight
        DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
          part_count = part_count + 1
          array(part_count) = cur%id
          cur => cur%next
        END DO
#endif
      CASE (c_dump_persistent_ids) ! particle weight
        IF (any_persistent_subset) THEN
          DO WHILE (ASSOCIATED(cur) .AND. (part_count < npoint_it))
            part_count = part_count + 1
            array(part_count) = id_registry%map(cur)
            cur => cur%next
          END DO
        END IF
      END SELECT
      ! If the current partlist is exhausted, switch to the next one
      IF (.NOT. ASSOCIATED(cur)) THEN
        CALL advance_particle_list(current_list, cur)
        IF (ASSOCIATED(current_list)) THEN
#if defined(PARTICLE_ID) || defined(PARTICLE_ID4)
          gpi_call_site = c_gpi_iter_i8_advance
#endif
          CALL generate_particle_ids(current_list)
        END IF
      END IF
    END DO
    npoint_it = part_count

    it_output_integer8 = 0

  END FUNCTION it_output_integer8

END MODULE iterators
