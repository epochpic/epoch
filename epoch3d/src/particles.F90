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

MODULE particles

  USE boundary
  USE partlist
#ifdef PREFETCH
  USE prefetch
#endif
  USE spin
  IMPLICIT NONE

CONTAINS

  SUBROUTINE push_particles

    ! 2nd order accurate particle pusher using parabolic weighting
    ! on and off the grid. The calculation of J looks rather odd
    ! Since it works by solving d(rho)/dt = div(J) and doing a 1st order
    ! Estimate of rho(t+1.5*dt) rather than calculating J directly
    ! This gives exact charge conservation on the grid

    ! Contains the integer cell position of the particle in x, y, z
    INTEGER :: cell_x1, cell_x2, cell_x3
    INTEGER :: cell_y1, cell_y2, cell_y3
    INTEGER :: cell_z1, cell_z2, cell_z3

    ! Xi (space factor see page 38 in manual)
    ! The code now uses gx and hx instead of xi0 and xi1

    ! J from a given particle, can be spread over up to 3 cells in
    ! Each direction due to parabolic weighting. We allocate 4 or 5
    ! Cells because the position of the particle at t = t+1.5dt is not
    ! known until later. This part of the algorithm could probably be
    ! Improved, but at the moment, this is just a straight copy of
    ! The core of the PSC algorithm
    INTEGER, PARAMETER :: sf0 = sf_min, sf1 = sf_max
    REAL(num) :: jxh
    REAL(num), DIMENSION(sf0-1:sf1+1) :: jyh
    REAL(num), DIMENSION(sf0-1:sf1+1,sf0-1:sf1+1) :: jzh

    ! Properties of the current particle. Copy out of particle arrays for speed
    REAL(num) :: part_x, part_y, part_z
    REAL(num) :: part_ux, part_uy, part_uz
    REAL(num) :: part_q, part_mc, ipart_mc, part_weight, part_m
#ifdef HC_PUSH
    REAL(num) :: beta_x, beta_y, beta_z, beta2, beta_dot_u, sigma
#endif

    ! Used for particle probes (to see of probe conditions are satisfied)
#ifndef NO_PARTICLE_PROBES
    REAL(num) :: init_part_x, final_part_x
    REAL(num) :: init_part_y, final_part_y
    REAL(num) :: init_part_z, final_part_z
    TYPE(particle_probe), POINTER :: current_probe
    TYPE(particle), POINTER :: particle_copy
    REAL(num) :: d_init, d_final
    REAL(num) :: probe_energy, part_mc2
#endif

    ! Contains the floating point version of the cell number (never actually
    ! used)
    REAL(num) :: cell_x_r, cell_y_r, cell_z_r

    ! The fraction of a cell between the particle position and the cell boundary
    REAL(num) :: cell_frac_x, cell_frac_y, cell_frac_z

    ! Weighting factors as Eqn 4.77 page 25 of manual
    ! Eqn 4.77 would be written as
    ! F(j-1) * gmx + F(j) * g0x + F(j+1) * gpx
    ! Defined at the particle position
    REAL(num), DIMENSION(sf_min-1:sf_max+1) :: gx, gy, gz

    ! Defined at the particle position - 0.5 grid cell in each direction
    ! This is to deal with the grid stagger
    REAL(num), DIMENSION(sf_min-1:sf_max+1) :: hx, hy, hz

    ! Fields at particle location
    REAL(num) :: ex_part, ey_part, ez_part, bx_part, by_part, bz_part

    ! P+, P- and Tau variables from Boris1970, page27 of manual
    REAL(num) :: uxp, uxm, uyp, uym, uzp, uzm
    REAL(num) :: tau, taux, tauy, tauz, taux2, tauy2, tauz2

    ! charge to mass ratio modified by normalisation
    REAL(num) :: cmratio, ccmratio

    ! Used by J update
    INTEGER :: xmin, xmax, ymin, ymax, zmin, zmax
    REAL(num) :: wx, wy, wz

    ! Temporary variables
    REAL(num) :: idx, idy, idz
    REAL(num) :: idtyz, idtxz, idtxy
    REAL(num) :: idt, dto2, dtco2
    REAL(num) :: fcx, fcy, fcz, fjx, fjy, fjz
    REAL(num) :: root, dtfac, gamma_rel, part_u2, third
    REAL(num) :: delta_x, delta_y, delta_z
    REAL(num) :: xfac1, xfac2, yfac1, yfac2, zfac1, zfac2
    REAL(num) :: gz_iz, hz_iz, hygz, hyhz, hzyfac1, hzyfac2, yzfac
    REAL(num) :: bnd_x_min, bnd_x_max
    REAL(num) :: bnd_y_min, bnd_y_max
    REAL(num) :: bnd_z_min, bnd_z_max
    INTEGER :: ispecies, ix, iy, iz, dcellx, dcelly, dcellz, cx, cy, cz
    INTEGER, DIMENSION(2*c_ndims) :: bc_species
    INTEGER(i8) :: ipart
#ifdef WORK_DONE_INTEGRATED
    REAL(num) :: tmp_x, tmp_y, tmp_z
    REAL(num) :: work_x, work_y, work_z
#endif
#ifndef NO_PARTICLE_PROBES
    LOGICAL :: probes_for_species
    REAL(num) :: gamma_rel_m1
    REAL(num) :: path_frac
#endif
#ifndef NO_TRACER_PARTICLES
    LOGICAL :: not_zero_current_species
#endif
    ! Particle weighting multiplication factor
#ifdef PARTICLE_SHAPE_BSPLINE3
    REAL(num) :: cf2
    REAL(num), PARAMETER :: fac = (1.0_num / 24.0_num)**c_ndims
#elif  PARTICLE_SHAPE_TOPHAT
    REAL(num), PARAMETER :: fac = 1.0_num
#else
    REAL(num) :: cf2
    REAL(num), PARAMETER :: fac = (0.5_num)**c_ndims
#endif
#ifdef DELTAF_METHOD
    REAL(num) :: weight_back
#endif
#ifdef SPIN
    REAL(num) :: part_sx, part_sy, part_sz
    REAL(num) :: ux_avg, uy_avg, uz_avg
    REAL(num) :: gamma_mid
    REAL(num) :: u_avg_dot_B, spin_f1, spin_f2, spin_f3, spin_f4
    REAL(num) :: spin_rotation_x, spin_rotation_y, spin_rotation_z
    REAL(num) :: spin_primex, spin_primey, spin_primez
    REAL(num) :: spin_a0, spin_a, chi2, erx, ery, erz, b_dot_e
    LOGICAL   :: chi_moment
    ! Holder of the three omega coefficients in T-BMT
    REAL(num) :: omega_B, omega_v, omega_E
#endif
    ! Uniform external fields, scaled like the unnormalised gathers
    REAL(num) :: ext_e(3), ext_b(3)
    TYPE(particle), POINTER :: current, next
    TYPE(particle_pointer_list), POINTER :: bnd_part_last, bnd_part_next

#ifdef PREFETCH
    CALL prefetch_particle(species_list(1)%attached_list%head)
#endif

    jx = 0.0_num
    jy = 0.0_num
    jz = 0.0_num

    gx = 0.0_num
    gy = 0.0_num
    gz = 0.0_num

    ! Unvarying multiplication factors

    idx = 1.0_num / dx
    idy = 1.0_num / dy
    idz = 1.0_num / dz
    idt = 1.0_num / dt
    dto2 = dt / 2.0_num
    dtco2 = c * dto2
    dtfac = 0.5_num * dt * fac
    third = 1.0_num / 3.0_num

    idtyz = idt * idy * idz * fac
    idtxz = idt * idx * idz * fac
    idtxy = idt * idx * idy * fac

    ext_e = external_e / fac
    ext_b = external_b / fac

    DO ispecies = 1, n_species
      current => species_list(ispecies)%attached_list%head

      IF (species_list(ispecies)%immobile) CYCLE
      IF (species_list(ispecies)%species_type == c_species_id_photon) THEN
#ifdef BREMSSTRAHLUNG
        IF (ispecies == bremsstrahlung_photon_species) THEN
          IF (bremsstrahlung_photon_dynamics) THEN
            CALL push_photons(ispecies)
          ELSE
            CYCLE
          END IF
        END IF
#endif
#ifdef PHOTONS
        IF (photon_dynamics) CALL push_photons(ispecies)
#endif
        CYCLE
      END IF

      bc_species = species_list(ispecies)%bc_particle
      IF ((bc_species(c_bd_x_min) == c_bc_thermal &
          .OR. bc_field(c_bd_x_min) == c_bc_cpml_laser &
          .OR. bc_field(c_bd_x_min) == c_bc_cpml_outflow) &
          .AND. x_min_boundary) THEN
        bnd_x_min = x_min_outer
      ELSE
        bnd_x_min = x_min_local
      END IF
      IF ((bc_species(c_bd_x_max) == c_bc_thermal &
          .OR. bc_field(c_bd_x_max) == c_bc_cpml_laser &
          .OR. bc_field(c_bd_x_max) == c_bc_cpml_outflow) &
          .AND. x_max_boundary) THEN
        bnd_x_max = x_max_outer
      ELSE
        bnd_x_max = x_max_local
      END IF
      IF ((bc_species(c_bd_y_min) == c_bc_thermal &
          .OR. bc_field(c_bd_y_min) == c_bc_cpml_laser &
          .OR. bc_field(c_bd_y_min) == c_bc_cpml_outflow) &
          .AND. y_min_boundary) THEN
        bnd_y_min = y_min_outer
      ELSE
        bnd_y_min = y_min_local
      END IF
      IF ((bc_species(c_bd_y_max) == c_bc_thermal &
          .OR. bc_field(c_bd_y_max) == c_bc_cpml_laser &
          .OR. bc_field(c_bd_y_max) == c_bc_cpml_outflow) &
          .AND. y_max_boundary) THEN
        bnd_y_max = y_max_outer
      ELSE
        bnd_y_max = y_max_local
      END IF
      IF ((bc_species(c_bd_z_min) == c_bc_thermal &
          .OR. bc_field(c_bd_z_min) == c_bc_cpml_laser &
          .OR. bc_field(c_bd_z_min) == c_bc_cpml_outflow) &
          .AND. z_min_boundary) THEN
        bnd_z_min = z_min_outer
      ELSE
        bnd_z_min = z_min_local
      END IF
      IF ((bc_species(c_bd_z_max) == c_bc_thermal &
          .OR. bc_field(c_bd_z_max) == c_bc_cpml_laser &
          .OR. bc_field(c_bd_z_max) == c_bc_cpml_outflow) &
          .AND. z_max_boundary) THEN
        bnd_z_max = z_max_outer
      ELSE
        bnd_z_max = z_max_local
      END IF

      ! Setup list of particles which may need boundary conditions applied
      ALLOCATE(species_list(ispecies)%boundary_particles)
      NULLIFY(species_list(ispecies)%boundary_particles%particle)
      NULLIFY(species_list(ispecies)%boundary_particles%next)
      NULLIFY(bnd_part_next)
      bnd_part_last => species_list(ispecies)%boundary_particles

#ifndef NO_PARTICLE_PROBES
      current_probe => species_list(ispecies)%attached_probes
      probes_for_species = ASSOCIATED(current_probe)
#if defined(PARTICLE_ID) || defined(PARTICLE_ID4) 
      IF (probes_for_species) THEN 
        CALL generate_particle_ids(species_list(ispecies)%attached_list)
        current => species_list(ispecies)%attached_list%head
      END IF
#endif
#endif
#ifndef NO_TRACER_PARTICLES
      not_zero_current_species = .NOT. species_list(ispecies)%zero_current
#endif

#ifdef PER_SPECIES_WEIGHT
      part_weight = species_list(ispecies)%weight
      fcx = idtyz * part_weight
      fcy = idtxz * part_weight
      fcz = idtxy * part_weight
#endif
#ifndef PER_PARTICLE_CHARGE_MASS
      part_q   = species_list(ispecies)%charge
      part_m   = species_list(ispecies)%mass
      part_mc  = c * species_list(ispecies)%mass
      ipart_mc = 1.0_num / part_mc
      cmratio  = part_q * dtfac * ipart_mc
      ccmratio = c * cmratio
#ifndef NO_PARTICLE_PROBES
      part_mc2 = c * part_mc
#endif
#endif
      ! If qed is turned on, leptons should use chi_dependent
        ! anomalous magentic dipole moment
#ifdef SPIN
      spin_a0 = species_list(ispecies)%anomalous_magnetic_moment
      ! a(chi) only for the species QED acts on, and only with the table
      chi_moment = amm_table_loaded .AND. use_tbmt .AND. &
          (species_list(ispecies)%species_type == c_species_id_electron &
          .OR. species_list(ispecies)%species_type == c_species_id_positron)
#endif
      !DEC$ VECTOR ALWAYS
      DO ipart = 1, species_list(ispecies)%attached_list%count
        next => current%next
#ifdef PREFETCH
        CALL prefetch_particle(next)
#endif
#ifndef PER_SPECIES_WEIGHT
        part_weight = current%weight
        fcx = idtyz * part_weight
        fcy = idtxz * part_weight
        fcz = idtxy * part_weight
#endif
#ifndef NO_PARTICLE_PROBES
        init_part_x = current%part_pos(1)
        init_part_y = current%part_pos(2)
        init_part_z = current%part_pos(3)
#endif
#ifdef PER_PARTICLE_CHARGE_MASS
        part_q   = current%charge
        part_m   = current%mass
        part_mc  = c * current%mass
        ipart_mc = 1.0_num / part_mc
        cmratio  = part_q * dtfac * ipart_mc
        ccmratio = c * cmratio
#ifndef NO_PARTICLE_PROBES
        part_mc2 = c * part_mc
#endif
#endif

        ! Copy the particle properties out for speed
        part_x  = current%part_pos(1) - x_grid_min_local
        part_y  = current%part_pos(2) - y_grid_min_local
        part_z  = current%part_pos(3) - z_grid_min_local
        part_ux = current%part_p(1) * ipart_mc
        part_uy = current%part_p(2) * ipart_mc
        part_uz = current%part_p(3) * ipart_mc

        ! Calculate v(t) from p(t)
        ! See PSC manual page (25-27)
        gamma_rel = SQRT(part_ux**2 + part_uy**2 + part_uz**2 + 1.0_num)
        root = dtco2 / gamma_rel

        ! Move particles to half timestep position to first order
        part_x = part_x + part_ux * root
        part_y = part_y + part_uy * root
        part_z = part_z + part_uz * root

#ifdef WORK_DONE_INTEGRATED
        ! This is the actual total work done by the fields: Results correspond
        ! with the electron's gamma factor
        root = cmratio / gamma_rel

        tmp_x = part_ux * root
        tmp_y = part_uy * root
        tmp_z = part_uz * root
#endif

        ! Grid cell position as a fraction.
#ifdef PARTICLE_SHAPE_TOPHAT
        cell_x_r = part_x * idx - 0.5_num
        cell_y_r = part_y * idy - 0.5_num
        cell_z_r = part_z * idz - 0.5_num
#else
        cell_x_r = part_x * idx
        cell_y_r = part_y * idy
        cell_z_r = part_z * idz
#endif
        ! Round cell position to nearest cell
        cell_x1 = FLOOR(cell_x_r + 0.5_num)
        ! Calculate fraction of cell between nearest cell boundary and particle
        cell_frac_x = REAL(cell_x1, num) - cell_x_r
        cell_x1 = cell_x1 + 1

        cell_y1 = FLOOR(cell_y_r + 0.5_num)
        cell_frac_y = REAL(cell_y1, num) - cell_y_r
        cell_y1 = cell_y1 + 1

        cell_z1 = FLOOR(cell_z_r + 0.5_num)
        cell_frac_z = REAL(cell_z1, num) - cell_z_r
        cell_z1 = cell_z1 + 1

        ! Particle weight factors as described in the manual, page25
        ! These weight grid properties onto particles
        ! Also used to weight particle properties onto grid, used later
        ! to calculate J
        ! NOTE: These weights require an additional multiplication factor!
#ifdef PARTICLE_SHAPE_BSPLINE3
#include "bspline3/gx.inc"
#elif  PARTICLE_SHAPE_TOPHAT
#include "tophat/gx.inc"
#else
#include "triangle/gx.inc"
#endif

        ! Now redo shifted by half a cell due to grid stagger.
        ! Use shifted version for ex in X, ey in Y, ez in Z
        ! And in Y&Z for bx, X&Z for by, X&Y for bz
        cell_x2 = FLOOR(cell_x_r)
        cell_frac_x = REAL(cell_x2, num) - cell_x_r + 0.5_num
        cell_x2 = cell_x2 + 1

        cell_y2 = FLOOR(cell_y_r)
        cell_frac_y = REAL(cell_y2, num) - cell_y_r + 0.5_num
        cell_y2 = cell_y2 + 1

        cell_z2 = FLOOR(cell_z_r)
        cell_frac_z = REAL(cell_z2, num) - cell_z_r + 0.5_num
        cell_z2 = cell_z2 + 1

        dcellx = 0
        dcelly = 0
        dcellz = 0
        ! NOTE: These weights require an additional multiplication factor!
#ifdef PARTICLE_SHAPE_BSPLINE3
#include "bspline3/hx_dcell.inc"
#elif  PARTICLE_SHAPE_TOPHAT
#include "tophat/hx_dcell.inc"
#else
#include "triangle/hx_dcell.inc"
#endif

        ! These are the electric and magnetic fields interpolated to the
        ! particle position. They have been checked and are correct.
        ! Actually checking this is messy.
#ifdef PARTICLE_SHAPE_BSPLINE3
#include "bspline3/e_part.inc"
#include "bspline3/b_part.inc"
#elif  PARTICLE_SHAPE_TOPHAT
#include "tophat/e_part.inc"
#include "tophat/b_part.inc"
#else
#include "triangle/e_part.inc"
#include "triangle/b_part.inc"
#endif
        IF (use_external_fields) THEN
          ex_part = ex_part + ext_e(1)
          ey_part = ey_part + ext_e(2)
          ez_part = ez_part + ext_e(3)
          bx_part = bx_part + ext_b(1)
          by_part = by_part + ext_b(2)
          bz_part = bz_part + ext_b(3)
        END IF

        ! update particle momenta using weighted fields
        uxm = part_ux + cmratio * ex_part
        uym = part_uy + cmratio * ey_part
        uzm = part_uz + cmratio * ez_part

#ifdef HC_PUSH
        ! Half timestep, then use Higuera-Cary push see
        ! https://aip.scitation.org/doi/10.1063/1.4979989
        gamma_rel = uxm**2 + uym**2 + uzm**2 + 1.0_num
        ! Interpolation weights are unnormalised; ccmratio includes fac.
        beta_x = ccmratio * bx_part
        beta_y = ccmratio * by_part
        beta_z = ccmratio * bz_part
        beta2 = beta_x**2 + beta_y**2 + beta_z**2
        sigma = gamma_rel - beta2
        beta_dot_u = beta_x * uxm + beta_y * uym + beta_z * uzm
        gamma_rel = sigma + SQRT(sigma**2 + 4.0_num * (beta2 + beta_dot_u**2))
        gamma_rel = SQRT(0.5_num * gamma_rel)
#else
        ! Half timestep, then use Boris1970 rotation, see Birdsall and Langdon
        gamma_rel = SQRT(uxm**2 + uym**2 + uzm**2 + 1.0_num)
#endif
#ifdef SPIN
        ! Time-centred gamma used by the rotation (Boris or HC); kept for
        ! the T-BMT step, since gamma_rel is overwritten with gamma^{n+1}
        gamma_mid = gamma_rel
#endif
        root = ccmratio / gamma_rel

        taux = bx_part * root
        tauy = by_part * root
        tauz = bz_part * root

        taux2 = taux**2
        tauy2 = tauy**2
        tauz2 = tauz**2

        tau = 1.0_num / (1.0_num + taux2 + tauy2 + tauz2)

        uxp = ((1.0_num + taux2 - tauy2 - tauz2) * uxm &
            + 2.0_num * ((taux * tauy + tauz) * uym &
            + (taux * tauz - tauy) * uzm)) * tau
        uyp = ((1.0_num - taux2 + tauy2 - tauz2) * uym &
            + 2.0_num * ((tauy * tauz + taux) * uzm &
            + (tauy * taux - tauz) * uxm)) * tau
        uzp = ((1.0_num - taux2 - tauy2 + tauz2) * uzm &
            + 2.0_num * ((tauz * taux + tauy) * uxm &
            + (tauz * tauy - taux) * uym)) * tau

        ! Rotation over, go to full timestep
        part_ux = uxp + cmratio * ex_part
        part_uy = uyp + cmratio * ey_part
        part_uz = uzp + cmratio * ez_part

        ! Calculate particle velocity from particle momentum
        part_u2 = part_ux**2 + part_uy**2 + part_uz**2
        gamma_rel = SQRT(part_u2 + 1.0_num)
        root = dtco2 / gamma_rel

        delta_x = part_ux * root
        delta_y = part_uy * root
        delta_z = part_uz * root

        ! Move particles to end of time step at 2nd order accuracy
        part_x = part_x + delta_x
        part_y = part_y + delta_y
        part_z = part_z + delta_z

        ! Now update spin according to T-BMT: ds/dt=-omega x s
        ! Also prob add a guard to detect those species that have
        ! anomalous magnetic moment defined.
#ifdef SPIN
        ! Overall logic:(1) compute omega using velocities at half-
        ! time step. (2) update spin using a Boris-like rotation
        part_sx = current%spin(1)
        part_sy = current%spin(2)
        part_sz = current%spin(3)

        ! beta at n+1/2: the velocity used by the rotation above,
        ! (u- + u+) / (2 gamma_mid), for both Boris and HC
        ux_avg = 0.5_num * (uxm + uxp) / gamma_mid
        uy_avg = 0.5_num * (uym + uyp) / gamma_mid
        uz_avg = 0.5_num * (uzm + uzp) / gamma_mid

        ! If use chi-dependent anomalous mag dipole moment, calculate
        ! chi usuing velocities at half time step and then use the lookup
        ! table to determine the anomalous moment.
        IF (chi_moment) THEN
          ! chi^2 = (gamma/E_s)^2 [(E + c beta x B)^2 - (beta.E)^2] at
          ! n+1/2; field sums are unnormalised, hence fac
          erx = ex_part + c * (uy_avg * bz_part - uz_avg * by_part)
          ery = ey_part + c * (uz_avg * bx_part - ux_avg * bz_part)
          erz = ez_part + c * (ux_avg * by_part - uy_avg * bx_part)
          b_dot_e = ux_avg * ex_part + uy_avg * ey_part + uz_avg * ez_part
          chi2 = (gamma_mid * fac / e_s)**2 &
              * (erx**2 + ery**2 + erz**2 - b_dot_e**2)
          spin_a = spin_a0 * anomalous_moment_factor(chi2)
        ELSE
          spin_a = spin_a0
        END IF

        ! Arc midpoint method -- inconsistent with HC and also more
        ! expensive. Kept here for reference

        ! Compute the half-time-step-tau vector by reusing old tau:
        !tau_half_x = taux / (1.0_num + SQRT(1 + taux2 + tauy2 + tauz2) )
        !tau_half_y = tauy / (1.0_num + SQRT(1 + taux2 + tauy2 + tauz2) )
        !tau_half_z = tauz / (1.0_num + SQRT(1 + taux2 + tauy2 + tauz2) )

        !taux2 = tau_half_x**2
        !tauy2 = tau_half_y**2
        !tauz2 = tau_half_z**2

        !tau = 1.0_num / (1.0_num + taux2 + tauy2 + tauz2)

        ! the normalised velocity u = v/c at the half time step
        ! note that gamma_mid is the gamma at half-time step, preserved from
        ! earlier
        !ux_avg = (((1.0_num + taux2 - tauy2 - tauz2) * uxm &
        !    + 2.0_num * ((tau_half_x * tau_half_y + tau_half_z) * uym &
        !    + (tau_half_x * tau_half_z - tau_half_y) * uzm)) * tau) / gamma_mid
        !uy_avg = (((1.0_num - taux2 + tauy2 - tauz2) * uym &
        !    + 2.0_num * ((tau_half_y * tau_half_z + tau_half_x) * uzm &
        !    + (tau_half_y * tau_half_x - tau_half_z) * uxm)) * tau) / gamma_mid
        !uz_avg = (((1.0_num - taux2 - tauy2 + tauz2) * uzm &
        !    + 2.0_num * ((tau_half_z * tau_half_x + tau_half_y) * uxm &
        !    + (tau_half_z * tau_half_y - tau_half_x) * uym)) * tau) / gamma_mid

        ! T-BMT precession (control block use_tbmt; off for tests)
        IF (use_tbmt) THEN
          ! The three omega coefficients in Qian (2.46)
          omega_B = spin_a + 1.0_num / gamma_mid
          omega_v = spin_a * gamma_mid &
              / (1.0_num + gamma_mid)
          omega_E = spin_a + 1.0_num / (1.0_num &
              + gamma_mid)

          ! Multiply by q/mc
          spin_f1 = part_q * omega_B / part_m
          spin_f2 = part_q * omega_v / part_m
          spin_f3 = part_q * omega_E / part_mc

          ! ds/dt = - spin_rotation(aka omega) x s
          ! spin_rotation = spin_f1*B - spin_f2*beta*B beta
              !       - spin_f3*beta x E
              ! where beta = v/c = u

          ! compute u dot B
          u_avg_dot_B = ux_avg * bx_part + uy_avg * by_part + uz_avg * bz_part

          ! As every term involves one field multiplication, a multiplicative
          ! factor "fac" is used to take care of particle shapes
          ! A prefactor of dt fac /2 is multiplied to the actual omega in the
          ! equation.
          !See later: spin_rotation is actually the "t_omega" vector
          spin_rotation_x = dtfac * ((spin_f1 * bx_part) &
              - spin_f2 * u_avg_dot_B * ux_avg &
              - spin_f3 * (uy_avg * ez_part - uz_avg * ey_part))
          spin_rotation_y = dtfac * ((spin_f1 * by_part) &
              - spin_f2 * u_avg_dot_B * uy_avg &
              - spin_f3 * (uz_avg * ex_part - ux_avg * ez_part))
          spin_rotation_z = dtfac * ((spin_f1 * bz_part) &
              - spin_f2 * u_avg_dot_B * uz_avg &
              - spin_f3 * (ux_avg * ey_part - uy_avg * ex_part))

          ! now perform a Boris-style rotation on the spin vector
          ! For calculation see my notes
          ! Define vector t_omega = dt/2 * spin_rotation
          ! S_updated = S_old + 2/(1+t_omega^2) S' cross t_omega
          ! where S' = S_old + S_old cross t_omega
          ! Note that spin_rotation in the code  is actually t_omega
          spin_f4 = 2.0_num / (1.0_num + spin_rotation_x*spin_rotation_x &
              + spin_rotation_y * spin_rotation_y &
              + spin_rotation_z * spin_rotation_z)

          spin_primex = part_sx + part_sy * spin_rotation_z &
              - part_sz * spin_rotation_y

          spin_primey = part_sy + part_sz * spin_rotation_x &
              - part_sx * spin_rotation_z

          spin_primez = part_sz + part_sx * spin_rotation_y &
              - part_sy * spin_rotation_x

          current%spin(1) = part_sx + spin_f4 * (spin_primey * spin_rotation_z &
              - spin_primez * spin_rotation_y)

          current%spin(2) = part_sy + spin_f4 * (spin_primez * spin_rotation_x &
              - spin_primex * spin_rotation_z)

          current%spin(3) = part_sz + spin_f4 * (spin_primex * spin_rotation_y &
              - spin_primey * spin_rotation_x)
        END IF
#endif



        ! particle has now finished move to end of timestep, so copy back
        ! into particle array
        current%part_pos = (/ part_x + x_grid_min_local, &
            part_y + y_grid_min_local, part_z + z_grid_min_local /)
        current%part_p   = part_mc * (/ part_ux, part_uy, part_uz /)

        ! Add particle to boundary candidate list
        IF (current%part_pos(1) < bnd_x_min &
            .OR. current%part_pos(1) > bnd_x_max &
            .OR. current%part_pos(2) < bnd_y_min &
            .OR. current%part_pos(2) > bnd_y_max &
            .OR. current%part_pos(3) < bnd_z_min &
            .OR. current%part_pos(3) > bnd_z_max) THEN
          ALLOCATE(bnd_part_next)
          bnd_part_next%particle => current
          bnd_part_last%next => bnd_part_next
          bnd_part_last => bnd_part_next
        END IF

#ifdef WORK_DONE_INTEGRATED
        ! This is the actual total work done by the fields: Results correspond
        ! with the electron's gamma factor
        root = cmratio / gamma_rel

        work_x = ex_part * (tmp_x + part_ux * root)
        work_y = ey_part * (tmp_y + part_uy * root)
        work_z = ez_part * (tmp_z + part_uz * root)

        current%work_x = work_x
        current%work_y = work_y
        current%work_z = work_z
        current%work_x_total = current%work_x_total + work_x
        current%work_y_total = current%work_y_total + work_y
        current%work_z_total = current%work_z_total + work_z
#endif

#ifndef NO_PARTICLE_PROBES
        final_part_x = current%part_pos(1)
        final_part_y = current%part_pos(2)
        final_part_z = current%part_pos(3)
#endif
        ! Original code calculates densities of electrons, ions and neutrals
        ! here. This has been removed to reduce memory footprint

        ! If the code is compiled with zero-current particle support then put in
        ! an IF statement so that the current is not calculated for this species
#ifndef NO_TRACER_PARTICLES
        IF (not_zero_current_species) THEN
#endif
          ! Now advance to t+1.5dt to calculate current. This is detailed in
          ! the manual between pages 37 and 41. The version coded up looks
          ! completely different to that in the manual, but is equivalent.
          ! Use t+1.5 dt so that can update J to t+dt at 2nd order
          part_x = part_x + delta_x
          part_y = part_y + delta_y
          part_z = part_z + delta_z

          ! Delta-f calcuation: subtract background from
          ! calculated current.
#ifdef DELTAF_METHOD
          weight_back = current%pvol * f0(ispecies, part_mc / c, current%part_p)
          fcx = idtyz * (part_weight - weight_back)
          fcy = idtxz * (part_weight - weight_back)
          fcz = idtxy * (part_weight - weight_back)
#endif

#ifdef PARTICLE_SHAPE_TOPHAT
          cell_x_r = part_x * idx - 0.5_num
          cell_y_r = part_y * idy - 0.5_num
          cell_z_r = part_z * idz - 0.5_num
#else
          cell_x_r = part_x * idx
          cell_y_r = part_y * idy
          cell_z_r = part_z * idz
#endif
          cell_x3 = FLOOR(cell_x_r + 0.5_num)
          cell_frac_x = REAL(cell_x3, num) - cell_x_r
          cell_x3 = cell_x3 + 1

          cell_y3 = FLOOR(cell_y_r + 0.5_num)
          cell_frac_y = REAL(cell_y3, num) - cell_y_r
          cell_y3 = cell_y3 + 1

          cell_z3 = FLOOR(cell_z_r + 0.5_num)
          cell_frac_z = REAL(cell_z3, num) - cell_z_r
          cell_z3 = cell_z3 + 1

          hx = 0.0_num
          hy = 0.0_num
          hz = 0.0_num

          dcellx = cell_x3 - cell_x1
          dcelly = cell_y3 - cell_y1
          dcellz = cell_z3 - cell_z1
          ! NOTE: These weights require an additional multiplication factor!
#ifdef PARTICLE_SHAPE_BSPLINE3
#include "bspline3/hx_dcell.inc"
#elif  PARTICLE_SHAPE_TOPHAT
#include "tophat/hx_dcell.inc"
#else
#include "triangle/hx_dcell.inc"
#endif

          ! Now change Xi1* to be Xi1*-Xi0*. This makes the representation of
          ! the current update much simpler
          hx = hx - gx
          hy = hy - gy
          hz = hz - gz

          ! Remember that due to CFL condition particle can never cross more
          ! than one gridcell in one timestep

          xmin = sf_min + (dcellx - 1) / 2
          xmax = sf_max + (dcellx + 1) / 2

          ymin = sf_min + (dcelly - 1) / 2
          ymax = sf_max + (dcelly + 1) / 2

          zmin = sf_min + (dcellz - 1) / 2
          zmax = sf_max + (dcellz + 1) / 2

          fjx = fcx * part_q
          fjy = fcy * part_q
          fjz = fcz * part_q

          jzh = 0.0_num
          DO iz = zmin, zmax
            cz = cell_z1 + iz
            zfac1 =         gz(iz) + 0.5_num * hz(iz)
            zfac2 = third * hz(iz) + 0.5_num * gz(iz)

            gz_iz = gz(iz)
            hz_iz = hz(iz)

            jyh = 0.0_num
            DO iy = ymin, ymax
              cy = cell_y1 + iy
              yfac1 =         gy(iy) + 0.5_num * hy(iy)
              yfac2 = third * hy(iy) + 0.5_num * gy(iy)

              hygz = hy(iy) * gz_iz
              hyhz = hy(iy) * hz_iz
              yzfac = gy(iy) * zfac1 + hy(iy) * zfac2
              hzyfac1 = hz_iz * yfac1
              hzyfac2 = hz_iz * yfac2

              jxh = 0.0_num
              DO ix = xmin, xmax
                cx = cell_x1 + ix
                xfac1 =         gx(ix) + 0.5_num * hx(ix)
                xfac2 = third * hx(ix) + 0.5_num * gx(ix)

                wx = hx(ix) * yzfac
                wy = xfac1 * hygz + xfac2 * hyhz
                wz = gx(ix) * hzyfac1 + hx(ix) * hzyfac2

                ! This is the bit that actually solves d(rho)/dt = -div(J)
                jxh = jxh - fjx * wx
                jyh(ix) = jyh(ix) - fjy * wy
                jzh(ix, iy) = jzh(ix, iy) - fjz * wz

                jx(cx, cy, cz) = jx(cx, cy, cz) + jxh
                jy(cx, cy, cz) = jy(cx, cy, cz) + jyh(ix)
                jz(cx, cy, cz) = jz(cx, cy, cz) + jzh(ix, iy)
              END DO
            END DO
          END DO
#ifndef NO_TRACER_PARTICLES
        END IF
#endif
#if !defined(NO_PARTICLE_PROBES) && !defined(NO_IO)
        IF (probes_for_species) THEN
          ! Compare the current particle with the parameters of any probes in
          ! the system. These particles are copied into a separate part of the
          ! output file.

          gamma_rel_m1 = part_u2 / (gamma_rel + 1.0_num)

          current_probe => species_list(ispecies)%attached_probes

          ! Cycle through probes
          DO WHILE(ASSOCIATED(current_probe))
            ! Note that this is the energy of a single REAL particle in the
            ! pseudoparticle, NOT the energy of the pseudoparticle
            probe_energy = gamma_rel_m1 * part_mc2

            ! Unidirectional probe
            IF (probe_energy > current_probe%ek_min) THEN
              IF (probe_energy < current_probe%ek_max) THEN

                d_init  = SUM(current_probe%normal * (current_probe%point &
                    - (/init_part_x, init_part_y, init_part_z/)))
                d_final = SUM(current_probe%normal * (current_probe%point &
                    - (/final_part_x, final_part_y, final_part_z/)))
                IF (d_final < 0.0_num .AND. d_init >= 0.0_num) THEN
                  ! this particle is wanted so copy it to the list associated
                  ! with this probe
                  ALLOCATE(particle_copy)
                  particle_copy = current
                  ! Fraction of step until particle hits probe
                  path_frac = SUM(current_probe%normal*(current_probe%point - &
                      (/init_part_x,init_part_y,init_part_z/))) &
                      /SUM(current_probe%normal * (/final_part_x-init_part_x, &
                      final_part_y-init_part_y, final_part_z-init_part_z/))
                  ! Position of particle on probe
                  particle_copy%part_pos = path_frac * &
                      (/final_part_x-init_part_x, &
                      final_part_y-init_part_y, &
                      final_part_z-init_part_z/) &
                      + (/init_part_x, init_part_y, init_part_z/)
#ifdef PROBE_TIME
                  ! Note: time variable corresponds to (time at x_init)+0.5*dt
                  particle_copy%probe_time = time + dt * (path_frac - 0.5_num)
#endif
                  CALL add_particle_to_partlist(&
                      current_probe%sampled_particles, particle_copy)
                  NULLIFY(particle_copy)
                END IF

              END IF
            END IF
            current_probe => current_probe%next
          END DO
        END IF
#endif
        current => next
      END DO

      ! Boundary list head contains no particle
      bnd_part_last => species_list(ispecies)%boundary_particles
      species_list(ispecies)%boundary_particles &
          => species_list(ispecies)%boundary_particles%next
      DEALLOCATE(bnd_part_last)
      IF (ASSOCIATED(bnd_part_next)) NULLIFY(bnd_part_next%next)
      CALL current_bcs(species=ispecies)
    END DO

    CALL particle_bcs

  END SUBROUTINE push_particles



  ! Background distribution function used for delta-f calculations.
  ! Specialise to a drifting (tri)-Maxwellian to simplify and ensure
  ! zero density/current divergence.
  ! Can effectively switch off deltaf method by setting zero background density.

  FUNCTION f0(ispecies, mass, p)

    INTEGER, INTENT(IN) :: ispecies
    REAL(num), INTENT(IN) :: mass
    REAL(num), DIMENSION(:), INTENT(IN) :: p
    REAL(num) :: f0
    REAL(num) :: Tx, Ty, Tz, driftx, drifty, driftz, density
    REAL(num) :: f0_exponent, norm, two_kb_mass, two_pi_kb_mass3
    TYPE(particle_species), POINTER :: species

    species => species_list(ispecies)

    IF (ABS(species%initial_conditions%density_back) > c_tiny) THEN
       two_kb_mass = 2.0_num * kb * mass
       two_pi_kb_mass3 = (pi * two_kb_mass)**3

       Tx = species%initial_conditions%temp_back(1)
       Ty = species%initial_conditions%temp_back(2)
       Tz = species%initial_conditions%temp_back(3)
       driftx  = species%initial_conditions%drift_back(1)
       drifty  = species%initial_conditions%drift_back(2)
       driftz  = species%initial_conditions%drift_back(3)
       density = species%initial_conditions%density_back
       f0_exponent = ((p(1) - driftx)**2 / Tx &
                    + (p(2) - drifty)**2 / Ty &
                    + (p(3) - driftz)**2 / Tz) / two_kb_mass
       norm = density / SQRT(two_pi_kb_mass3 * Tx * Ty * Tz)
       f0 = norm * EXP(-f0_exponent)
    ELSE
       f0 = 0.0_num
    END IF

  END FUNCTION f0



#if defined(PHOTONS) || defined(BREMSSTRAHLUNG)
  SUBROUTINE push_photons(ispecies)

    ! Very simple photon pusher
    ! Properties of the current particle. Copy out of particle arrays for speed
    REAL(num) :: delta_x, delta_y, delta_z
    INTEGER,INTENT(IN) :: ispecies
    INTEGER, DIMENSION(2*c_ndims) :: bc_species
    REAL(num) :: current_energy, dtfac, fac
    REAL(num) :: bnd_x_min, bnd_x_max
    REAL(num) :: bnd_y_min, bnd_y_max
    REAL(num) :: bnd_z_min, bnd_z_max
    TYPE(particle), POINTER :: current
    TYPE(particle_pointer_list), POINTER :: bnd_part_last, bnd_part_next

    ! Used for particle probes (to see of probe conditions are satisfied)
#ifndef NO_PARTICLE_PROBES
    REAL(num) :: init_part_x, final_part_x
    REAL(num) :: init_part_y, final_part_y
    REAL(num) :: init_part_z, final_part_z
    TYPE(particle_probe), POINTER :: current_probe
    TYPE(particle), POINTER :: particle_copy
    REAL(num) :: d_init, d_final
    LOGICAL :: probes_for_species
    REAL(num) :: path_frac
#endif

    IF (species_list(ispecies)%attached_list%count == 0) RETURN

    bc_species = species_list(ispecies)%bc_particle
    IF ((bc_species(c_bd_x_min) == c_bc_thermal &
        .OR. bc_field(c_bd_x_min) == c_bc_cpml_laser &
        .OR. bc_field(c_bd_x_min) == c_bc_cpml_outflow) &
        .AND. x_min_boundary) THEN
      bnd_x_min = x_min_outer
    ELSE
      bnd_x_min = x_min_local
    END IF
    IF ((bc_species(c_bd_x_max) == c_bc_thermal &
        .OR. bc_field(c_bd_x_max) == c_bc_cpml_laser &
        .OR. bc_field(c_bd_x_max) == c_bc_cpml_outflow) &
        .AND. x_max_boundary) THEN
      bnd_x_max = x_max_outer
    ELSE
      bnd_x_max = x_max_local
    END IF
    IF ((bc_species(c_bd_y_min) == c_bc_thermal &
        .OR. bc_field(c_bd_y_min) == c_bc_cpml_laser &
        .OR. bc_field(c_bd_y_min) == c_bc_cpml_outflow) &
        .AND. y_min_boundary) THEN
      bnd_y_min = y_min_outer
    ELSE
      bnd_y_min = y_min_local
    END IF
    IF ((bc_species(c_bd_y_max) == c_bc_thermal &
        .OR. bc_field(c_bd_y_max) == c_bc_cpml_laser &
        .OR. bc_field(c_bd_y_max) == c_bc_cpml_outflow) &
        .AND. y_max_boundary) THEN
      bnd_y_max = y_max_outer
    ELSE
      bnd_y_max = y_max_local
    END IF
    IF ((bc_species(c_bd_z_min) == c_bc_thermal &
        .OR. bc_field(c_bd_z_min) == c_bc_cpml_laser &
        .OR. bc_field(c_bd_z_min) == c_bc_cpml_outflow) &
        .AND. z_min_boundary) THEN
      bnd_z_min = z_min_outer
    ELSE
      bnd_z_min = z_min_local
    END IF
    IF ((bc_species(c_bd_z_max) == c_bc_thermal &
        .OR. bc_field(c_bd_z_max) == c_bc_cpml_laser &
        .OR. bc_field(c_bd_z_max) == c_bc_cpml_outflow) &
        .AND. z_max_boundary) THEN
      bnd_z_max = z_max_outer
    ELSE
      bnd_z_max = z_max_local
    END IF

    ! Setup list of particles which may need boundary conditions applied
    ALLOCATE(species_list(ispecies)%boundary_particles)
    NULLIFY(species_list(ispecies)%boundary_particles%particle)
    NULLIFY(species_list(ispecies)%boundary_particles%next)
    NULLIFY(bnd_part_next)
    bnd_part_last => species_list(ispecies)%boundary_particles

#ifndef NO_PARTICLE_PROBES
    current_probe => species_list(ispecies)%attached_probes
    probes_for_species = ASSOCIATED(current_probe)
#if defined(PARTICLE_ID) || defined(PARTICLE_ID4) 
    IF (probes_for_species) THEN 
      CALL generate_particle_ids(species_list(ispecies)%attached_list)
    END IF
#endif
#endif
    dtfac = dt * c**2

    ! set current to point to head of list
    current => species_list(ispecies)%attached_list%head
    ! loop over photons
    DO WHILE(ASSOCIATED(current))
      ! Note that this is the energy of a single REAL particle in the
      ! pseudoparticle, NOT the energy of the pseudoparticle
      current_energy = current%particle_energy

      fac = dtfac / current_energy
      delta_x = current%part_p(1) * fac
      delta_y = current%part_p(2) * fac
      delta_z = current%part_p(3) * fac
#ifndef NO_PARTICLE_PROBES
      init_part_x = current%part_pos(1)
      init_part_y = current%part_pos(2)
      init_part_z = current%part_pos(3)
#endif
      current%part_pos = current%part_pos + (/delta_x, delta_y, delta_z/)
#ifndef NO_PARTICLE_PROBES
      final_part_x = current%part_pos(1)
      final_part_y = current%part_pos(2)
      final_part_z = current%part_pos(3)
#endif

      ! Add particle to boundary candidate list
      IF (current%part_pos(1) < bnd_x_min &
          .OR. current%part_pos(1) > bnd_x_max &
          .OR. current%part_pos(2) < bnd_y_min &
          .OR. current%part_pos(2) > bnd_y_max &
          .OR. current%part_pos(3) < bnd_z_min &
          .OR. current%part_pos(3) > bnd_z_max) THEN
        ALLOCATE(bnd_part_next)
        bnd_part_next%particle => current
        bnd_part_last%next => bnd_part_next
        bnd_part_last => bnd_part_next
      END IF

#ifndef NO_PARTICLE_PROBES
      IF (probes_for_species) THEN
        ! Compare the current particle with the parameters of any probes in
        ! the system. These particles are copied into a separate part of the
        ! output file.

        current_probe => species_list(ispecies)%attached_probes

        ! Cycle through probes
        DO WHILE(ASSOCIATED(current_probe))
          ! Unidirectional probe
          IF (current_energy > current_probe%ek_min) THEN
            IF (current_energy < current_probe%ek_max) THEN

              d_init  = SUM(current_probe%normal * (current_probe%point &
                  - (/init_part_x, init_part_y, init_part_z/)))
              d_final = SUM(current_probe%normal * (current_probe%point &
                  - (/final_part_x, final_part_y, final_part_z/)))
              IF (d_final < 0.0_num .AND. d_init >= 0.0_num) THEN
                ! this particle is wanted so copy it to the list associated
                ! with this probe
                ALLOCATE(particle_copy)
                particle_copy = current
                ! Fraction of step until particle hits probe
                path_frac = SUM(current_probe%normal*(current_probe%point - &
                    (/init_part_x,init_part_y,init_part_z/))) &
                    /SUM(current_probe%normal * (/final_part_x-init_part_x, &
                    final_part_y-init_part_y, &
                    final_part_z-init_part_z/))
                ! Position of particle on probe
                particle_copy%part_pos = path_frac * &
                    (/final_part_x-init_part_x, &
                    final_part_y-init_part_y, &
                    final_part_z-init_part_z/) &
                    + (/init_part_x,init_part_y,init_part_z/)
#ifdef PROBE_TIME
                ! Note: time variable corresponds to (time at x_init)+0.5*dt
                particle_copy%probe_time = time + dt * (path_frac - 0.5_num)
#endif
                CALL add_particle_to_partlist(&
                    current_probe%sampled_particles, particle_copy)
                NULLIFY(particle_copy)
              END IF

            END IF
          END IF
          current_probe => current_probe%next
        END DO
      END IF
#endif

      current => current%next
    END DO

    ! Boundary list head contains no particle
    bnd_part_last => species_list(ispecies)%boundary_particles
    species_list(ispecies)%boundary_particles &
        => species_list(ispecies)%boundary_particles%next
    DEALLOCATE(bnd_part_last)
    IF (ASSOCIATED(bnd_part_next)) NULLIFY(bnd_part_next%next)

  END SUBROUTINE push_photons
#endif



  SUBROUTINE rotate_p(part, cos_theta, phi, part_p)

    ! Let the polar axis be defined as the initial momentum direction of the
    ! particle, part. This subroutine rotates that momentum direction by the
    ! polar angle theta (we read in cos(theta)), and the azimuthal angle phi,
    ! without changing the magnitude.
    !
    ! If we have already calculated the magnitude of the particle's momentum,
    ! part_p, this can also be fed into the subroutine to speed up the
    ! calculation

    TYPE(particle), POINTER :: part
    REAL(num), INTENT(IN) :: cos_theta, phi
    REAL(num), OPTIONAL :: part_p
    REAL(num) :: p, frac_p, pcos_theta, sin_theta, psin_theta
    REAL(num) :: ux, uy, uz, pfrac_uz, cos_phi, term_1, term_2

    ! Extract particle momentum
    IF (PRESENT(part_p)) THEN
      p = part_p
    ELSE
      p = SQRT(part%part_p(1)**2 + part%part_p(2)**2 + part%part_p(3)**2)
    END IF
    frac_p = 1.0_num / p

    ! Precalculate repeated terms
    sin_theta = SQRT(1.0_num - cos_theta**2)
    pcos_theta = p * cos_theta
    psin_theta = p * sin_theta
    uz = part%part_p(3) * frac_p

    IF (ABS(1.0_num - uz) < 1.0e-10_num) THEN
      ! Special case if the polar direction points along z
      part%part_p(1) = psin_theta * COS(phi)
      part%part_p(2) = psin_theta * SIN(phi)
      part%part_p(3) = pcos_theta * SIGN(1.0_num, uz)
    ELSE
      ! Precalculate repeated terms
      ux = part%part_p(1) * frac_p
      uy = part%part_p(2) * frac_p
      pfrac_uz = p / SQRT(1.0_num - uz**2)
      cos_phi = COS(phi)
      term_1 = sin_theta * cos_phi * uz * pfrac_uz + pcos_theta
      term_2 = sin_theta * SIN(phi) * pfrac_uz

      part%part_p(1) = ux * term_1 - uy * term_2
      part%part_p(2) = uy * term_1 + ux * term_2
      part%part_p(3) = uz * pcos_theta &
          + cos_phi * sin_theta * (uz**2 - 1.0_num) * pfrac_uz
    END IF

  END SUBROUTINE rotate_p

END MODULE particles
