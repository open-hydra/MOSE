!> @brief The gas velocity of the face state of an inflow record, bc%u_face, for the couplers (hydra-MI2): the
!>        driver of BoundaryConditions.InletFaceVelocity (checks/boundary-conditions/inlet-face-velocity).
!>
!> Sets the case of the working directory up as the MOSE program does (input.ini, INPUT/), then evaluates its state
!> once as hydra-MI2 does before a particle sweep that no gas iteration precedes (MI2_Coupling.f90,
!> Evaluate_Finest_Grid): the derived variables, the time step and the residual (ghost cells, fluxes, boundary
!> fluxes), without an update. It then writes one line per boundary record of the types 401-404 and 408 (a grain 502
!> of mode 2 is a 404 by then):
!>     u_face <record> <type> <face> <srm_inflow T/F> <u> <v> <w>
!> the three components in ES24.16; check.py holds them against the face state of each record computed apart.
program MOSE_inlet_face_velocity
  use MOSE_Advanced_Types_m,    only: MOSE_simulation_type
  use MOSE_Config_Types_m,      only: obj_sim_param, obj_multirate, obj_time_scheme
  use MOSE_Procedures_m,        only: MOSE_type
  use MOSE_Lib_Preconditioning, only: Update_Derived_Variables
  use MOSE_Mod_dt,              only: Compute_dt
  use MOSE_Mod_Explicit,        only: Assemble_Residual
  use MOSE_Mod_MPI
  implicit none
  type(MOSE_type)            :: MOSE
  type(MOSE_simulation_type) :: simulation
  integer                    :: r

  call mpi_init_env()
  obj_sim_param%nthreads = 1
  obj_multirate%empty_external_function = .true.

  call MOSE%setup( simulation )

  !$omp parallel
  call Update_Derived_Variables( simulation%domain(1) )
  !$omp end parallel
  simulation%domain(1)%dtglobal = 1d5
  call Compute_dt( simulation%domain(1), obj_time_scheme%cfl, obj_time_scheme%vnn, obj_time_scheme%rampa_cfl_iter )
  !$omp parallel
  call Assemble_Residual( simulation%domain(1), No_Source )
  !$omp end parallel

  do r = 1, size(simulation%domain(1)%bc)
    select case ( simulation%domain(1)%bc(r)%type )
    case (401:404, 408)
      write(*,'(A,I0,1X,I0,1X,I0,1X,L1,3(1X,ES24.16))') ' u_face ', r, simulation%domain(1)%bc(r)%type, &
        simulation%domain(1)%bc(r)%f, simulation%domain(1)%bc(r)%srm_inflow, simulation%domain(1)%bc(r)%u_face
    end select
  end do

  call mpi_finalize_env()

contains

  subroutine No_Source ( domain )
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
  end subroutine No_Source

end program MOSE_inlet_face_velocity
