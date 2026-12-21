"""parameters.py - Parámetros calibrables y presets del simulador de entosis v2.

Unidades temporales: Δt = 10 min (6 ticks/h). Calentamiento por defecto: 12 h (72 ticks).
Ensayo principal: 24 h (144 ticks).
"""
from __future__ import annotations

from dataclasses import asdict, dataclass, replace


@dataclass
class SimulationParams:
    # Diseño experimental y escalado temporal
    n_cells: int = 800
    dt_min: float = 10.0
    warmup_hours: float = 12.0
    assay_hours: float = 24.0
    seed: int = 42

    # Pools iniciales medios por célula (X01 variabilidad log-normal)
    rhoa_init: float = 100.0
    rock_init: float = 60.0
    mlc2_init: float = 120.0
    actina_init: float = 120.0
    ecad_init: float = 50.0
    p190a_init: float = 40.0
    gef_init: float = 30.0
    lys_init: float = 30.0
    cell_cv: float = 0.28           # X01: CV heterogeneidad log-normal

    # M0: entorno y farmacocinética
    narc_uM: float = 0.0
    y27632: float = 0.0             # 0 = ausente, 0.5 = parcial, 1.0 = saturante (10 uM)
    k_in_narc: float = 1.15         # E04: velocidad de entrada intracelular de Narc (1/h)
    k_clear_narc: float = 0.0       # E03: 0 sin washout; >0 simula washout/clearance
    washout_hour: float | None = None
    k_clear_y27: float = 0.0
    # Estímulos opcionales N2 (M0: E09-E16)
    ecm_stiff: float = 0.0
    hypoxia: float = 0.0
    gluc_low: float = 0.0
    acid_env: float = 0.0
    atp_ext: float = 0.0
    ros_ext: float = 0.0
    inflam: float = 0.0
    serum_lig: float = 1.0

    # M1: contactos y adhesión
    rho_dens: float = 1.0
    kappa_c: float = 0.085          # C01: p_c = 1 - exp(-kappa_c * rho_dens)
    p_break: float = 0.14           # C02: ruptura antes de estabilizar adhesión
    A_est: float = 28.0             # umbral de estabilización en Cx_P
    k_cad_on: float = 0.18          # C03
    k_cad_off: float = 0.05         # C04

    # M2: señalización RhoA / ROCK1 / p190A
    k_gef_P: float = 0.015          # R01 proximal
    k_gef_D: float = 0.024          # R02 distal
    k_gap_P: float = 0.062          # R03 proximal (mayor por p190A reclutado en contacto)
    k_gap_D: float = 0.028          # R04 distal
    k_hyd_rho: float = 0.032        # R05/R06
    k_rk_on: float = 0.035          # R07/R08 (fracción por pareja)
    k_rk_off: float = 0.14          # R09/R10
    y27_potency: float = 4.2        # potencia Y27632 en R12/R13 (epistasis ~90-99%)
    k_y_off: float = 0.035          # R14 (disociación Y27632)
    p190_knockdown: float = 1.0     # 1.0 = normal, 0.0 = knockdown p190A
    p190_host_only: bool = False    # Q3: True = p190A solo actúa en el huésped
    rock_activity: float = 1.0      # 0.0 = ROCK1 KD / bloqueo total

    # M3: MLC2 / pMLC2 / Actomiosina
    k_mlc_P: float = 0.042          # A01
    k_mlc_D: float = 0.058          # A02
    k_mlcp_base: float = 0.14       # A03/A04 (desfosforilación basal pMLC2)
    k_am_on: float = 0.09           # A05/A06
    k_am_off: float = 0.08          # A07/A08
    k_diff_cx: float = 0.03         # A09 intercambio Cx_P <-> Cx_D

    # M4: polarización mecánica
    theta_A: float = 10.0           # P01: umbral de Ecad_u para pasar E1->E2
    tau_pol: int = 2                # P01: ticks sostenidos
    k_relax_P: float = 0.08         # P02: relajación proximal por E-cadherina/p190A
    k_pol_shift: float = 0.06       # P03: polarización cortical distal
    theta_P: float = 3.0            # P04: umbral de carga de membrana

    # M5: asignación de rol IC vs HC
    theta_M: float = 3.5            # Ro01: umbral ΔM
    w_M: float = 2.5                # Ro01: ancho sigmoide
    p_role_max: float = 0.08        # Ro01: probabilidad máxima por tick de iniciar E3
    td_min_role: float = 3.0        # Ro01: umbral mecánico distal mínimo (actomiosina)
    td_scale_role: float = 8.0      # Ro01: escala rampa de actomiosina distal
    theta_abort: float = 0.5        # Ro02
    tau_abort: int = 4              # Ro02

    # M6: internalización
    k_prog: float = 1.65            # I01: avance hacia N_int
    m_TD: float = 14.0              # escala tensión distal
    u_A: float = 18.0               # escala adhesión A
    T_ref: float = 80.0             # escala deformabilidad D = max(0, 1 - T/T_ref)
    k_rev: float = 0.08             # I02: retroceso mecánico
    N_c: float = 12.0               # I03: umbral compromiso
    tau_commit: int = 2             # I03: ticks sostenidos
    N_int: float = 26.0             # I04: cierre vacuola
    tau_E3: int = 10                # I05: expiración de intento fallido (O09)

    # M7: vacuola entótica
    tau_mat: int = 3                # V01/V08: maduración temprana + emisión ficha Dec
    k_hyd_vac: float = 0.16         # V02
    k_hyd_deg: float = 0.06         # V03
    k_lys_rec: float = 0.08         # V04
    kappa_L: float = 0.0            # V09: efecto opcional de Narc sobre lisosomas (N3)

    # M8: destinos de la célula interna (calibrados a D4: ~55% Death, ~17.2% Release, ~1.7% Div, ~26.1% NoChg)
    h_m_death: float = 0.0145       # F01/F02: hazard muerte por tick
    h_r_rel: float = 0.0046         # F03: hazard liberación/escape por tick
    h_d_div: float = 0.00046        # F07: hazard mitosis intravacuolar por tick
    tau_ref: int = 6                # H03: periodo refractario post-escape (1 h)
    det_thresh: float = 1.0         # F02: referencia de daño acumulado

    # M9: farmacología Narciclasina y mecanismos alternativos
    narc_mech: str = "M-N1"         # "M-N1" (Ph01 RhoA), "M-N2" (Ph02 GEF), "M-N3" (Ph03 p190A)
    k_narc: float = 0.18            # potencia máxima Narciclasina
    ec50_narc: float = 0.18         # EC50 efectiva (uM) -> D1 0.1/0.5/1.0 uM
    hill_narc: float = 1.0
    decay_hyp: str = "H-a"          # "H-a" (por defecto), "H-b" (feedback), "H-c" (MLCP retardada)
    # Parámetros H-a / H-b / H-c (caída pMLC2 entre 6 h y 16 h observada en D3)
    k_ha_decay: float = 0.42        # H-a: decaimiento exposición intracelular tras onset (1/h)
    t_ha_onset_h: float = 5.5
    k_hb_fb: float = 0.032          # H-b: agotamiento/retroalimentación dependiente de pMLC2 acumulada
    k_hc_mlcp: float = 2.6          # H-c: activación retardada de fosfatasa MLCP (multiplicador adicional)
    t_hc_onset_h: float = 6.0
    t_hc_tau_h: float = 2.5

    # Opcionales N2/N3
    enable_n2_n3: bool = False
    p_prolif_free: float = 0.0      # E17 (off para comparabilidad O01)
    p_death_basal: float = 0.0      # E18
    k_n_tox: float = 0.0            # Ph10
    p_swap: float = 0.0             # Ro03

    def to_dict(self) -> dict:
        return asdict(self)

    def with_overrides(self, **kwargs) -> "SimulationParams":
        return replace(self, **kwargs)


def make_preset(name: str, **overrides) -> SimulationParams:
    """Presets reproducibles para todos los escenarios del plan de validación."""
    base = SimulationParams()
    presets = {
        "baseline_veh": {},
        "narc_0.1": {"narc_uM": 0.1},
        "narc_0.5": {"narc_uM": 0.5},
        "narc_1.0": {"narc_uM": 1.0},
        "y27632": {"y27632": 1.0},
        "combo": {"narc_uM": 1.0, "y27632": 1.0},
        "H-a": {"narc_uM": 1.0, "decay_hyp": "H-a"},
        "H-b": {"narc_uM": 1.0, "decay_hyp": "H-b"},
        "H-c": {"narc_uM": 1.0, "decay_hyp": "H-c"},
        "M-N1": {"narc_uM": 1.0, "narc_mech": "M-N1"},
        "M-N2": {"narc_uM": 1.0, "narc_mech": "M-N2"},
        "M-N3": {"narc_uM": 1.0, "narc_mech": "M-N3"},
        "Q3_host_only": {"narc_uM": 1.0, "p190_host_only": True},
        "Q2_washout_6h": {"narc_uM": 1.0, "washout_hour": 6.0, "k_clear_narc": 0.85},
        "full_n2_n3": {"narc_uM": 1.0, "enable_n2_n3": True, "ecm_stiff": 0.5, "hypoxia": 0.2},
        "partial_y27_narc": {"narc_uM": 1.0, "y27632": 0.25},
        "p190_kd": {"narc_uM": 1.0, "p190_knockdown": 0.0},
        "rock1_kd": {"narc_uM": 1.0, "rock_activity": 0.0},
    }
    if name not in presets:
        raise ValueError(f"Preset desconocido '{name}'. Opciones: {sorted(presets)}")
    kw = dict(presets[name])
    kw.update(overrides)
    return base.with_overrides(**kw)
