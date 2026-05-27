! ============================================================================
! Simplified Aerosol Thermodynamics Model
! ----------------------------------------------------------------------------
! Educational example for NH3-HNO3-H2SO4-H2O equilibrium calculations.
! ============================================================================

!> 作用：集中定义热力学计算所需的常量与分子量。
MODULE aerosol_constants
  IMPLICIT NONE

  ! Physical constants
  REAL(8), PARAMETER :: R_gas = 8.314d0      ! Gas constant J/(mol*K)
  REAL(8), PARAMETER :: R_atm = 82.06d0      ! Gas constant atm*cm3/(mol*K)
  REAL(8), PARAMETER :: TEMP_REF = 298.15d0  ! Reference temperature K

  ! Molecular weights (g/mol)
  REAL(8), PARAMETER :: MW_NH3 = 17.03d0
  REAL(8), PARAMETER :: MW_HNO3 = 63.01d0
  REAL(8), PARAMETER :: MW_H2SO4 = 98.08d0
  REAL(8), PARAMETER :: MW_NH4NO3 = 80.04d0
  REAL(8), PARAMETER :: MW_NH42SO4 = 132.14d0
  REAL(8), PARAMETER :: MW_H2O = 18.015d0

END MODULE aerosol_constants

! ============================================================================

!> 作用：提供所有热力学辅助函数（平衡常数、潮解点、水含量等）。
MODULE thermodynamic_functions
  USE aerosol_constants
  IMPLICIT NONE

CONTAINS

  !> 作用：计算 NH4NO3 在给定温度下的解离常数 Kp。
  FUNCTION calc_Kp_NH4NO3(T) RESULT(Kp)
    REAL(8), INTENT(IN) :: T
    REAL(8) :: Kp
    REAL(8) :: term1, term2

    term1 = 24084.0d0 / T
    term2 = 6.025d0 * LOG(T / TEMP_REF)

    Kp = EXP(118.87d0 - term1 - term2)

    ! convert atm^2 to ppb^2 assuming 1 atm total pressure
    Kp = Kp * 1.0d18
  END FUNCTION calc_Kp_NH4NO3

  !> 作用：估算 NH4NO3 的潮解相对湿度（DRH）。
  FUNCTION calc_DRH_NH4NO3(T) RESULT(DRH)
    REAL(8), INTENT(IN) :: T
    REAL(8) :: DRH

    DRH = EXP(723.7d0 / T + 1.6954d0) * 100.0d0
  END FUNCTION calc_DRH_NH4NO3

  !> 作用：提供 (NH4)2SO4 的潮解相对湿度（简化常数）。
  FUNCTION calc_DRH_NH42SO4(T) RESULT(DRH)
    REAL(8), INTENT(IN) :: T
    REAL(8) :: DRH

    ! constant value at 298 K (simplified)
    DRH = 79.9d0
  END FUNCTION calc_DRH_NH42SO4

  !> 作用：基于简化的 ZSR 关系估算气溶胶中吸湿水含量。
  FUNCTION calc_aerosol_water(RH, mol_NH42SO4) RESULT(water_content)
    REAL(8), INTENT(IN) :: RH, mol_NH42SO4
    REAL(8) :: water_content
    REAL(8) :: m0_NH42SO4

    IF (RH > 80.0d0) THEN
      m0_NH42SO4 = 0.104d0 * (100.0d0 / RH - 1.0d0)**(-1)
      water_content = mol_NH42SO4 / m0_NH42SO4 * MW_H2O / 1000.0d0
    ELSE
      water_content = 0.0d0
    END IF
  END FUNCTION calc_aerosol_water

END MODULE thermodynamic_functions

! ============================================================================

!> 作用：整合热力学函数以求解气-粒相平衡分配。
MODULE aerosol_equilibrium
  USE aerosol_constants
  USE thermodynamic_functions
  IMPLICIT NONE

CONTAINS

  !> 作用：根据总氨和总硫酸盐判断系统处于贫氨或富氨状态。
  FUNCTION determine_regime(TA, TS) RESULT(regime)
    REAL(8), INTENT(IN) :: TA, TS
    INTEGER :: regime

    IF (TA < 2.0d0 * TS) THEN
      regime = 1
    ELSE
      regime = 2
    END IF
  END FUNCTION determine_regime

  !> 作用：在相对湿度低于 DRH 时求解固态 NH4NO3 的平衡量。
  SUBROUTINE calc_solid_NH4NO3(T, RH, TA, TN, TS, aerosol_NH4NO3)
    REAL(8), INTENT(IN) :: T, RH, TA, TN, TS
    REAL(8), INTENT(OUT) :: aerosol_NH4NO3
    REAL(8) :: free_NH3, Kp, DRH
    REAL(8) :: xi_NH3, xi_HNO3, product, x
    REAL(8) :: a, b, c, discriminant

    DRH = calc_DRH_NH4NO3(T)
    IF (RH > DRH) THEN
      aerosol_NH4NO3 = 0.0d0
      PRINT *, "Warning: RH exceeds DRH, liquid treatment recommended."
      RETURN
    END IF

    free_NH3 = TA - 2.0d0 * TS
    IF (free_NH3 < 0.0d0) free_NH3 = 0.0d0

    xi_NH3 = free_NH3 * R_atm * T * 1.0d9
    xi_HNO3 = TN * R_atm * T * 1.0d9

    Kp = calc_Kp_NH4NO3(T)

    product = xi_NH3 * xi_HNO3
    IF (product < Kp) THEN
      aerosol_NH4NO3 = 0.0d0
      RETURN
    END IF

    a = 1.0d0
    b = -(xi_NH3 + xi_HNO3)
    c = product - Kp

    discriminant = b**2 - 4.0d0 * a * c
    IF (discriminant < 0.0d0) THEN
      aerosol_NH4NO3 = 0.0d0
      RETURN
    END IF

    x = (-b - SQRT(discriminant)) / (2.0d0 * a)

    aerosol_NH4NO3 = x / (R_atm * T * 1.0d9)
  END SUBROUTINE calc_solid_NH4NO3

  !> 作用：主求解器，输出各气相与气溶胶物种的平衡分布。
  SUBROUTINE solve_equilibrium(T, RH, TA, TN, TS, &
                                gas_NH3, gas_HNO3, &
                                aerosol_NH4, aerosol_NO3, aerosol_SO4, &
                                aerosol_water, total_aerosol_mass)
    REAL(8), INTENT(IN) :: T, RH, TA, TN, TS
    REAL(8), INTENT(OUT) :: gas_NH3, gas_HNO3
    REAL(8), INTENT(OUT) :: aerosol_NH4, aerosol_NO3, aerosol_SO4
    REAL(8), INTENT(OUT) :: aerosol_water, total_aerosol_mass

    INTEGER :: regime
    REAL(8) :: aerosol_NH4NO3, free_NH3
    REAL(8) :: DRH_NH4NO3, DRH_NH42SO4

    gas_NH3 = 0.0d0
    gas_HNO3 = 0.0d0
    aerosol_NH4 = 0.0d0
    aerosol_NO3 = 0.0d0
    aerosol_SO4 = TS
    aerosol_water = 0.0d0

    regime = determine_regime(TA, TS)

    DRH_NH4NO3 = calc_DRH_NH4NO3(T)
    DRH_NH42SO4 = calc_DRH_NH42SO4(T)

    SELECT CASE (regime)
    CASE (1)
      PRINT *, "Regime: ammonia poor"
      aerosol_NH4 = TA
      gas_HNO3 = TN
      gas_NH3 = 0.0d0
      aerosol_NO3 = 0.0d0

      IF (RH > DRH_NH42SO4) THEN
        aerosol_water = calc_aerosol_water(RH, TS)
      END IF

    CASE (2)
      PRINT *, "Regime: ammonia rich"

      aerosol_NH4 = 2.0d0 * TS
      aerosol_SO4 = TS
      free_NH3 = TA - 2.0d0 * TS

      IF (RH < DRH_NH4NO3) THEN
        PRINT *, "NH4NO3: solid"
        CALL calc_solid_NH4NO3(T, RH, free_NH3, TN, TS, aerosol_NH4NO3)

        aerosol_NO3 = aerosol_NH4NO3
        aerosol_NH4 = aerosol_NH4 + aerosol_NH4NO3
        gas_NH3 = free_NH3 - aerosol_NH4NO3
        gas_HNO3 = TN - aerosol_NH4NO3
      ELSE
        PRINT *, "NH4NO3: aqueous"
        aerosol_NH4NO3 = MIN(free_NH3, TN) * 0.8d0

        aerosol_NO3 = aerosol_NH4NO3
        aerosol_NH4 = aerosol_NH4 + aerosol_NH4NO3
        gas_NH3 = free_NH3 - aerosol_NH4NO3
        gas_HNO3 = TN - aerosol_NH4NO3

        aerosol_water = calc_aerosol_water(RH, TS + aerosol_NH4NO3)
      END IF
    END SELECT

    total_aerosol_mass = aerosol_NH4 * MW_NH3 * 1.0d6 + &
                         aerosol_NO3 * MW_HNO3 * 1.0d6 + &
                         aerosol_SO4 * MW_H2SO4 * 1.0d6 + &
                         aerosol_water * MW_H2O * 1.0d6
  END SUBROUTINE solve_equilibrium

END MODULE aerosol_equilibrium

! ============================================================================

!> 作用：示例主程序，设定输入并调用求解器输出平衡结果。
PROGRAM aerosol_thermodynamics_model
  USE aerosol_constants
  USE thermodynamic_functions
  USE aerosol_equilibrium
  IMPLICIT NONE

  REAL(8) :: temperature
  REAL(8) :: relative_humidity
  REAL(8) :: total_ammonia
  REAL(8) :: total_nitrate
  REAL(8) :: total_sulfate
  REAL(8) :: TA_mol, TN_mol, TS_mol
  REAL(8) :: gas_NH3, gas_HNO3
  REAL(8) :: aerosol_NH4, aerosol_NO3, aerosol_SO4
  REAL(8) :: aerosol_water, total_PM

  PRINT *, "============================================"
  PRINT *, "Simplified Aerosol Thermodynamics Model"
  PRINT *, "============================================"
  PRINT *, ""

  temperature = 298.15d0
  relative_humidity = 75.0d0
  total_ammonia = 10.0d0
  total_nitrate = 10.0d0
  total_sulfate = 10.0d0

  TA_mol = total_ammonia / MW_NH3 * 1.0d-6
  TN_mol = total_nitrate / MW_HNO3 * 1.0d-6
  TS_mol = total_sulfate / MW_H2SO4 * 1.0d-6

  PRINT *, "Input conditions:"
  PRINT *, "  Temperature:       ", temperature, " K"
  PRINT *, "  Relative humidity: ", relative_humidity, " %"
  PRINT *, "  Total NH3:         ", total_ammonia, " ug/m3"
  PRINT *, "  Total HNO3:        ", total_nitrate, " ug/m3"
  PRINT *, "  Total H2SO4:       ", total_sulfate, " ug/m3"
  PRINT *, ""

  CALL solve_equilibrium(temperature, relative_humidity, &
                         TA_mol, TN_mol, TS_mol, &
                         gas_NH3, gas_HNO3, &
                         aerosol_NH4, aerosol_NO3, aerosol_SO4, &
                         aerosol_water, total_PM)

  PRINT *, "============================================"
  PRINT *, "Results"
  PRINT *, "============================================"
  PRINT *, ""
  PRINT *, "Gas phase concentrations:"
  PRINT *, "  NH3(g):   ", gas_NH3 * MW_NH3 * 1.0d6, " ug/m3"
  PRINT *, "  HNO3(g):  ", gas_HNO3 * MW_HNO3 * 1.0d6, " ug/m3"
  PRINT *, ""
  PRINT *, "Aerosol phase concentrations:"
  PRINT *, "  NH4+:     ", aerosol_NH4 * MW_NH3 * 1.0d6, " ug/m3"
  PRINT *, "  NO3-:     ", aerosol_NO3 * MW_HNO3 * 1.0d6, " ug/m3"
  PRINT *, "  SO4 2-:   ", aerosol_SO4 * MW_H2SO4 * 1.0d6, " ug/m3"
  PRINT *, "  H2O:      ", aerosol_water * MW_H2O * 1.0d6, " ug/m3"
  PRINT *, ""
  PRINT *, "Total PM mass: ", total_PM, " ug/m3"
  PRINT *, ""
  PRINT *, "============================================"

END PROGRAM aerosol_thermodynamics_model
