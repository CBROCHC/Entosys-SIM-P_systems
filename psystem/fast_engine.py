"""fast_engine.py - Motor vectorizado NumPy de alta velocidad para Entosis v2 (catálogo de 120 reglas, M0-M11).

Diseñado para ejecutar poblaciones realistas (N = 800 células, 10-20 réplicas,
calentamiento 12 h + ensayo 24 h con Δt = 10 min) en pocos segundos, manteniendo:
  - Contadores enteros exactos (`int64`) y redondeo estocástico (`X03`)
  - Heterogeneidad log-normal inicial (`X01`) y fase de ciclo uniforme (`X04`)
  - Conservación estequiométrica estricta de los pools (`RhoA_tot`, `ROCK_tot`, `MLC2_tot`,
    `Actina_tot`, `Ecad_tot`, `p190A_tot`, `GEF_tot`)
  - Exclusión mutua de huésped ocupado (`hosting_count`, evita anidamiento > 1 y huéspedes muertos)
  - Ficha de decisión explícita `Dec` (`V08`) consumida por competencia entre destinos (`F02`/`F03`/`F07`)
  - Auditoría de invariantes (`O08`) en cada tick (0 violaciones esperadas)
  - Soporte completo de las 3 hipótesis de caída de pMLC2 (`H-a` por defecto, `H-b`, `H-c`),
    los 3 mecanismos de Narciclasina (`M-N1`/`Ph01`, `M-N2`/`Ph02`, `M-N3`/`Ph03`),
    localización de p190A (`Q3`: ambos vs. huésped), washout (`Q2`), estímulos N2 (`E09-E16`)
    y reglas N3 (`Ro03`, `V09`/`κ_L`, `E17-E18`, `Ph10`)
  - Exportación `to_recording()` compatible con el formato de visor GUI
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from .parameters import SimulationParams

# Estados discretos de cada célula
ST_FREE = 0        # E0 libre
ST_CONTACT = 1     # E1 contacto dinámico
ST_POLAR = 2       # E2 polarizada
ST_IC = 3          # E3 asignada como célula invasora (IC)
ST_HC = 4          # E3 asignada como huésped (HC)
ST_COMMIT_IC = 5   # E3 comprometida (I03 cumplido, no abortable)
ST_IN_VAC = 6      # E4 internalizada dentro de vacuola del huésped
ST_DEAD = 7        # Muerta / disuelta por Φ (F08)

# Destino de cada evento de internalización
FATE_NONE = 0      # NoChange (sigue viva dentro de vacuola al cierre)
FATE_DEATH = 1     # Muerte entótica (F02 -> F08)
FATE_RELEASE = 2   # Escape / liberación (F03 -> F10)
FATE_DIVISION = 3  # División intravacuolar (F07; en N1 registra destino sin expandir N)


def _stoch_round(x: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """Redondeo estocástico X03: floor(x) + Bernoulli(frac(x))."""
    x_pos = np.maximum(0.0, x)
    base = np.floor(x_pos)
    frac = x_pos - base
    return (base + (rng.random(x_pos.shape) < frac)).astype(np.int64)


def _sample_lognormal_int(mean: float, cv: float, n: int, rng: np.random.Generator, minimum: int = 1) -> np.ndarray:
    if mean <= 0:
        return np.zeros(n, dtype=np.int64)
    if cv <= 0:
        return np.full(n, int(round(mean)), dtype=np.int64)
    sigma2 = math.log(1.0 + cv * cv)
    mu = math.log(mean) - 0.5 * sigma2
    vals = np.rint(rng.lognormal(mu, math.sqrt(sigma2), size=n)).astype(np.int64)
    return np.maximum(minimum, vals)


@dataclass
class RunResult:
    params: SimulationParams
    times_h: np.ndarray
    entosis_pct_curve: np.ndarray
    pmlc2_rel_curve: np.ndarray
    pmlc2_abs_curve: np.ndarray
    mean_P_curve: np.ndarray
    mean_dM_curve: np.ndarray
    mean_A_curve: np.ndarray
    mean_T_curve: np.ndarray
    active_contacts_curve: np.ndarray
    failed_attempts_curve: np.ndarray
    # Resumen final en assay_hours (24 h)
    entosis_pct_final: float
    n_entosis_events: int
    n_failed_attempts: int
    n_contacts_formed: int
    fates_counts: dict[str, int]
    fates_pct: dict[str, float]
    time_to_int_h: np.ndarray
    vac_duration_h: np.ndarray
    invariants_ok: bool
    invariant_violations: int
    violation_details: list[str]
    recording: dict | None = None
    pmlc2_at_hours: dict[float, float] = field(default_factory=dict)


class FastEntosisSimulator:
    """Ejecuta una simulación completa (calentamiento + ensayo) para `SimulationParams`."""

    def __init__(self, params: SimulationParams, veh_pmlc2_ref: float | None = None,
                 record_gui: bool = False, gui_max_cells: int = 60):
        self.p = params
        self.rng = np.random.default_rng(params.seed)
        self.veh_pmlc2_ref = veh_pmlc2_ref
        self.record_gui = record_gui
        self.gui_max_cells = gui_max_cells

        N = params.n_cells
        self.N = N
        cv = params.cell_cv

        # Totales conservados iniciales (X01)
        rho_tot = _sample_lognormal_int(params.rhoa_init, cv, N, self.rng, minimum=10)
        rock_tot = _sample_lognormal_int(params.rock_init, cv, N, self.rng, minimum=6)
        mlc_tot = _sample_lognormal_int(params.mlc2_init, cv, N, self.rng, minimum=12)
        act_tot = _sample_lognormal_int(params.actina_init, cv, N, self.rng, minimum=12)
        ecad_tot = _sample_lognormal_int(params.ecad_init, cv, N, self.rng, minimum=6)
        p190_tot = _sample_lognormal_int(params.p190a_init, cv, N, self.rng, minimum=4)
        gef_tot = _sample_lognormal_int(params.gef_init, cv, N, self.rng, minimum=4)
        lys_tot = _sample_lognormal_int(params.lys_init, cv, N, self.rng, minimum=4)

        # Reparto mitad y mitad entre Cx_P (proximal) y Cx_D (distal)
        self.rho_gdp_P = rho_tot // 2
        self.rho_gdp_D = rho_tot - self.rho_gdp_P
        self.rho_gtp_P = np.zeros(N, dtype=np.int64)
        self.rho_gtp_D = np.zeros(N, dtype=np.int64)

        self.rock_i_P = rock_tot // 2
        self.rock_i_D = rock_tot - self.rock_i_P
        self.rock_a_P = np.zeros(N, dtype=np.int64)
        self.rock_a_D = np.zeros(N, dtype=np.int64)
        self.rock_y_P = np.zeros(N, dtype=np.int64)
        self.rock_y_D = np.zeros(N, dtype=np.int64)

        self.mlc2_P = mlc_tot // 2
        self.mlc2_D = mlc_tot - self.mlc2_P
        self.pmlc2_P = np.zeros(N, dtype=np.int64)
        self.pmlc2_D = np.zeros(N, dtype=np.int64)
        self.am_P = np.zeros(N, dtype=np.int64)
        self.am_D = np.zeros(N, dtype=np.int64)
        self.act_f_P = act_tot // 2
        self.act_f_D = act_tot - self.act_f_P

        self.ecad_f = ecad_tot.copy()
        self.ecad_u = np.zeros(N, dtype=np.int64)

        self.gap_a = p190_tot.copy()
        self.gap_i = np.zeros(N, dtype=np.int64)
        self.gef_a = gef_tot.copy()
        self.gef_i = np.zeros(N, dtype=np.int64)
        self.lys = lys_tot.copy()

        # Invariantes de referencia (constantes exactas por célula)
        self.inv_rho = rho_tot.copy()
        self.inv_rock = rock_tot.copy()
        self.inv_mlc = mlc_tot.copy()
        self.inv_act = act_tot.copy()
        self.inv_ecad = ecad_tot.copy()
        self.inv_p190 = p190_tot.copy()
        self.inv_gef = gef_tot.copy()

        # Estados estructurales
        self.state = np.full(N, ST_FREE, dtype=np.int64)
        self.partner = np.full(N, -1, dtype=np.int64)
        self.host_of = np.full(N, -1, dtype=np.int64)
        self.hosting_count = np.zeros(N, dtype=np.int64)   # células internas vivas dentro de este huésped
        self.charge = np.zeros(N, dtype=np.int64)          # P04 (-1, 0, 1)
        self.cycle_phase = self.rng.random(N)              # X04

        # Contadores dinámicos de intento / vacuola / destino
        self.prog = np.zeros(N, dtype=np.float64)
        self.streak_pol = np.zeros(N, dtype=np.int64)      # P01 τ_pol
        self.streak_abort = np.zeros(N, dtype=np.int64)    # Ro02 τ_abort
        self.streak_commit = np.zeros(N, dtype=np.int64)   # I03 τ_commit
        self.streak_e3 = np.zeros(N, dtype=np.int64)       # I05 τ_E3
        self.vac_age = np.zeros(N, dtype=np.int64)         # V01 τ_mat
        self.vac_mat = np.zeros(N, dtype=bool)
        self.dec_token = np.zeros(N, dtype=np.int64)       # Ficha única Dec (V08 -> competencia F02/F03/F07)
        self.hid = np.zeros(N, dtype=np.float64)
        self.det = np.zeros(N, dtype=np.float64)           # F01: daño acumulado (integral del riesgo de muerte)
        self.refract = np.zeros(N, dtype=np.int64)         # H03 τ_ref
        self.contact_tick = np.full(N, -1, dtype=np.int64)
        self.int_tick = np.full(N, -1, dtype=np.int64)

        # Registro de eventos de entosis (un evento por internalización completada I04)
        self.events_ic: list[int] = []
        self.events_hc: list[int] = []
        self.events_t_int: list[int] = []
        self.events_t_end: list[int] = []
        self.events_fate: list[int] = []
        self.cell_active_event = np.full(N, -1, dtype=np.int64)
        self.n_failed_attempts = 0
        self.n_contacts_formed = 0

        # Estado farmacológico y de adaptación (M0 / M9)
        self.narc_conc = 0.0
        self.y27_conc = 0.0
        self.pmlc2_excess_ema = 0.0       # H-b: retroalimentación adaptativa acumulada
        self.veh_baseline_pmlc2 = None

        # Chequeo de invariantes
        self.inv_violations = 0
        self.violation_details: list[str] = []

        # Opcional: grabación compacta para el visor GUI
        self.gui_frames = []
        self.gui_fates = []
        self.gui_links: dict[tuple[str, str], int] = {}
        self.gui_prev_state = None

    def _pmlc2_tot(self) -> np.ndarray:
        return self.pmlc2_P + self.pmlc2_D + self.am_P + self.am_D

    def _check_invariants(self, tick: int) -> None:
        v = []
        if not np.all((self.rho_gdp_P + self.rho_gdp_D + self.rho_gtp_P + self.rho_gtp_D
                       + self.rock_a_P + self.rock_a_D + self.rock_y_P + self.rock_y_D) == self.inv_rho):
            v.append(f"t={tick}: RhoA_tot no conservado")
        if not np.all((self.rock_i_P + self.rock_i_D + self.rock_a_P + self.rock_a_D
                       + self.rock_y_P + self.rock_y_D) == self.inv_rock):
            v.append(f"t={tick}: ROCK_tot no conservado")
        if not np.all((self.mlc2_P + self.mlc2_D + self.pmlc2_P + self.pmlc2_D
                       + self.am_P + self.am_D) == self.inv_mlc):
            v.append(f"t={tick}: MLC2_tot no conservado")
        if not np.all((self.act_f_P + self.act_f_D + self.am_P + self.am_D) == self.inv_act):
            v.append(f"t={tick}: Actina_tot no conservado")
        if not np.all((self.ecad_f + self.ecad_u) == self.inv_ecad):
            v.append(f"t={tick}: Ecad_tot no conservado")
        if not np.all((self.gap_a + self.gap_i) == self.inv_p190):
            v.append(f"t={tick}: p190A_tot no conservado")
        if not np.all((self.gef_a + self.gef_i) == self.inv_gef):
            v.append(f"t={tick}: GEF_tot no conservado")
        for arr_name in (
            "rho_gdp_P", "rho_gdp_D", "rho_gtp_P", "rho_gtp_D",
            "rock_i_P", "rock_i_D", "rock_a_P", "rock_a_D", "rock_y_P", "rock_y_D",
            "mlc2_P", "mlc2_D", "pmlc2_P", "pmlc2_D", "am_P", "am_D", "act_f_P", "act_f_D",
            "ecad_f", "ecad_u", "gap_a", "gap_i", "gef_a", "gef_i", "lys", "hosting_count",
        ):
            if np.any(getattr(self, arr_name) < 0):
                v.append(f"t={tick}: contador negativo en {arr_name}")
        if np.any(self.det < 0.0) or np.any(self.hid < 0.0) or np.any(self.prog < 0.0):
            v.append(f"t={tick}: variable continua negativa (det/hid/prog)")
        # Ficha Dec: binaria y solo presente en células dentro de vacuola
        if np.any((self.dec_token < 0) | (self.dec_token > 1)):
            v.append(f"t={tick}: ficha Dec fuera de {{0, 1}}")
        if np.any((self.state != ST_IN_VAC) & (self.dec_token != 0)):
            v.append(f"t={tick}: ficha Dec activa fuera de vacuola")
        # Simetría de parejas activas
        paired = np.where((self.state >= ST_CONTACT) & (self.state <= ST_COMMIT_IC))[0]
        if len(paired):
            ps = self.partner[paired]
            if np.any(ps < 0) or np.any(self.partner[ps] != paired):
                v.append(f"t={tick}: enlace partner asimétrico")
        # Validez de células en vacuola (profundidad max 1, huésped vivo) y consistencia de hosting_count
        inv = np.where(self.state == ST_IN_VAC)[0]
        expected_host = np.zeros(self.N, dtype=np.int64)
        if len(inv):
            hs = self.host_of[inv]
            if np.any(hs < 0) or np.any(self.state[hs] == ST_DEAD) or np.any(self.state[hs] == ST_IN_VAC):
                v.append(f"t={tick}: huésped inválido o anidamiento > 1")
            else:
                np.add.at(expected_host, hs, 1)
        if not np.all(self.hosting_count == expected_host):
            v.append(f"t={tick}: hosting_count inconsistente")
        if v:
            self.inv_violations += len(v)
            self.violation_details.extend(v[:5])

    def _transfer_exact(self, src_from: np.ndarray, src_to: np.ndarray,
                        flux: np.ndarray, rng: np.random.Generator) -> np.ndarray:
        """Aplica flujo entero acotado por el inventario origen."""
        n = np.minimum(src_from, _stoch_round(flux, rng))
        src_from -= n
        src_to += n
        return n

    def _step_signaling(self, t_assay_h: float, is_assay: bool) -> None:
        p = self.p
        rng = self.rng
        alive = (self.state != ST_DEAD)
        in_contact = (self.state >= ST_CONTACT) & (self.state <= ST_COMMIT_IC)

        # ---- M0: concentración efectiva de fármacos y estímulos ----
        if is_assay:
            if p.washout_hour is not None and t_assay_h >= p.washout_hour:
                self.narc_conc *= math.exp(-max(0.0, p.k_clear_narc) * (p.dt_min / 60.0))
                self.y27_conc *= math.exp(-max(0.0, p.k_clear_y27) * (p.dt_min / 60.0))
            else:
                # Entrada farmacocinética rápida al entorno intracelular (E04/E05)
                self.narc_conc = p.narc_uM * (1.0 - math.exp(-p.k_in_narc * (t_assay_h + p.dt_min / 60.0)))
                if p.k_clear_narc > 0 and p.washout_hour is None:
                    self.narc_conc *= math.exp(-p.k_clear_narc * t_assay_h)
                self.y27_conc = p.y27632
                if p.k_clear_y27 > 0 and p.washout_hour is None:
                    self.y27_conc *= math.exp(-p.k_clear_y27 * t_assay_h)
        else:
            self.narc_conc = 0.0
            self.y27_conc = 0.0

        # Potencia Hill / Emax de Narciclasina (M9)
        if self.narc_conc > 0:
            c_h = self.narc_conc ** p.hill_narc
            ec_h = max(1e-6, p.ec50_narc) ** p.hill_narc
            narc_eff = p.k_narc * c_h / (ec_h + c_h)
        else:
            narc_eff = 0.0

        # ---- Hipótesis de caída de pMLC2 (6 h -> 16 h, D3) — aisladas con if/elif/elif ----
        mlcp_mult = 1.0
        if is_assay and p.narc_uM > 0:
            if p.decay_hyp == "H-a":
                # H-a (por defecto): desensibilización / degradación intracelular de Narc (Ph04) tras onset
                if t_assay_h > p.t_ha_onset_h:
                    narc_eff *= math.exp(-p.k_ha_decay * (t_assay_h - p.t_ha_onset_h))
            elif p.decay_hyp == "H-b":
                # H-b: retroalimentación negativa dependiente del exceso acumulado de pMLC2 (Ph05)
                if self.veh_baseline_pmlc2 is not None and self.veh_baseline_pmlc2 > 0:
                    cur_rel = float(self._pmlc2_tot()[alive].mean()) / self.veh_baseline_pmlc2
                    self.pmlc2_excess_ema += p.k_hb_fb * max(0.0, cur_rel - 1.0)
                narc_eff *= 1.0 / (1.0 + 3.2 * (self.pmlc2_excess_ema ** 1.35))
            elif p.decay_hyp == "H-c":
                # H-c: activación adaptativa retardada de MLCP/fosfatasa (Ph06)
                if t_assay_h > p.t_hc_onset_h:
                    ramp = 1.0 - math.exp(-(t_assay_h - p.t_hc_onset_h) / max(0.1, p.t_hc_tau_h))
                    mlcp_mult = 1.0 + p.k_hc_mlcp * ramp

        # Efecto adicional N2 (ECM, hipoxia, estrés metabólico, ligandos séricos)
        n2_boost = 0.0
        if p.enable_n2_n3:
            n2_boost = (0.06 * p.ecm_stiff + 0.05 * p.hypoxia + 0.04 * p.gluc_low
                        + 0.03 * p.acid_env + 0.02 * (p.serum_lig - 1.0))

        # ---- M1: adhesión E-cadherina (C03 / C04) ----
        cad_on_flux = np.where(in_contact, p.k_cad_on * self.ecad_f, 0.0)
        cad_off_flux = np.where(in_contact, p.k_cad_off * self.ecad_u, p.k_cad_off * 3.0 * self.ecad_u)
        self._transfer_exact(self.ecad_f, self.ecad_u, cad_on_flux, rng)
        self._transfer_exact(self.ecad_u, self.ecad_f, cad_off_flux, rng)

        # ---- M2 + M9: RhoA / GEF / p190A ----
        gef_narc_mult = 1.0
        gap_narc_mult = 1.0
        rho_narc_add = 0.0
        if p.narc_mech == "M-N1":          # Ph01: activación directa de RhoA
            rho_narc_add = narc_eff
        elif p.narc_mech == "M-N2":        # Ph02: activación de GEF
            gef_narc_mult = 1.0 + 18.0 * narc_eff
        elif p.narc_mech == "M-N3":        # Ph03: inhibición de p190A
            gap_narc_mult = max(0.05, 1.0 - 0.95 * (narc_eff / max(1e-6, p.k_narc))) if narc_eff > 0 else 1.0

        # Q3: localización de p190A (ambas vs. solo huésped)
        p190_factor_P = np.full(self.N, p.p190_knockdown, dtype=np.float64)
        if p.p190_host_only:
            p190_factor_P = np.where(self.state == ST_IC, 0.0, p.p190_knockdown)

        gef_norm = self.gef_a / max(1.0, p.gef_init)
        gap_norm = (self.gap_a / max(1.0, p.p190a_init)) * gap_narc_mult
        ecad_frac = self.ecad_u / np.maximum(1.0, self.inv_ecad)

        # R01/R02 + Ph01 (sesgo cortical hacia Cx_D)
        rate_act_P = np.where(alive, p.k_gef_P * gef_norm * gef_narc_mult + rho_narc_add * 0.78 + n2_boost, 0.0)
        rate_act_D = np.where(alive, p.k_gef_D * gef_norm * gef_narc_mult + rho_narc_add * 1.22 + n2_boost, 0.0)
        # R03/R04 + R05/R06: GAP + hidrólisis GTP
        rate_inact_P = np.where(alive, p.k_gap_P * gap_norm * p190_factor_P * (1.0 + 1.4 * ecad_frac) + p.k_hyd_rho, 0.0)
        rate_inact_D = np.where(alive, p.k_gap_D * gap_norm * p.p190_knockdown + p.k_hyd_rho, 0.0)

        self._transfer_exact(self.rho_gdp_P, self.rho_gtp_P, self.rho_gdp_P * np.minimum(0.95, rate_act_P), rng)
        self._transfer_exact(self.rho_gdp_D, self.rho_gtp_D, self.rho_gdp_D * np.minimum(0.95, rate_act_D), rng)
        self._transfer_exact(self.rho_gtp_P, self.rho_gdp_P, self.rho_gtp_P * np.minimum(0.95, rate_inact_P), rng)
        self._transfer_exact(self.rho_gtp_D, self.rho_gdp_D, self.rho_gtp_D * np.minimum(0.95, rate_inact_D), rng)

        # ---- M2: unión/disociación ROCK1 (R07-R10) y bloqueo reversible por Y27632 (R12-R14, Ph07) ----
        rk_on_P = np.minimum(self.rho_gtp_P, self.rock_i_P) * min(0.95, p.k_rk_on * p.rock_activity)
        rk_on_D = np.minimum(self.rho_gtp_D, self.rock_i_D) * min(0.95, p.k_rk_on * p.rock_activity)
        n_on_P = np.minimum(np.minimum(self.rho_gtp_P, self.rock_i_P), _stoch_round(rk_on_P, rng))
        n_on_D = np.minimum(np.minimum(self.rho_gtp_D, self.rock_i_D), _stoch_round(rk_on_D, rng))
        self.rho_gtp_P -= n_on_P; self.rock_i_P -= n_on_P; self.rock_a_P += n_on_P
        self.rho_gtp_D -= n_on_D; self.rock_i_D -= n_on_D; self.rock_a_D += n_on_D

        n_off_P = np.minimum(self.rock_a_P, _stoch_round(self.rock_a_P * p.k_rk_off, rng))
        n_off_D = np.minimum(self.rock_a_D, _stoch_round(self.rock_a_D * p.k_rk_off, rng))
        self.rock_a_P -= n_off_P; self.rho_gtp_P += n_off_P; self.rock_i_P += n_off_P
        self.rock_a_D -= n_off_D; self.rho_gtp_D += n_off_D; self.rock_i_D += n_off_D

        # R12/R13: Y27632 actúa únicamente sobre ROCK1 (epistasis downstream limpia, sin hacks adicionales)
        if self.y27_conc > 0:
            y_frac = 1.0 - math.exp(-p.y27_potency * self.y27_conc)
            self._transfer_exact(self.rock_a_P, self.rock_y_P, self.rock_a_P * y_frac, rng)
            self._transfer_exact(self.rock_a_D, self.rock_y_D, self.rock_a_D * y_frac, rng)
        # R14: liberación reversible lenta de Y27632
        y_off_rate = p.k_y_off if self.y27_conc < 0.05 else p.k_y_off * 0.25
        self._transfer_exact(self.rock_y_P, self.rock_a_P, self.rock_y_P * y_off_rate, rng)
        self._transfer_exact(self.rock_y_D, self.rock_a_D, self.rock_y_D * y_off_rate, rng)

        # ---- M3: fosforilación/desfosforilación MLC2 y ensamblaje actomiosina (A01-A09) ----
        mlc_p_flux = np.where(alive, self.mlc2_P * np.minimum(0.95, p.k_mlc_P * (self.rock_a_P / 6.0)), 0.0)
        mlc_d_flux = np.where(alive, self.mlc2_D * np.minimum(0.95, p.k_mlc_D * (self.rock_a_D / 6.0)), 0.0)
        self._transfer_exact(self.mlc2_P, self.pmlc2_P, mlc_p_flux, rng)
        self._transfer_exact(self.mlc2_D, self.pmlc2_D, mlc_d_flux, rng)

        mlcp_rate = min(0.95, p.k_mlcp_base * mlcp_mult)
        self._transfer_exact(self.pmlc2_P, self.mlc2_P, self.pmlc2_P * mlcp_rate, rng)
        self._transfer_exact(self.pmlc2_D, self.mlc2_D, self.pmlc2_D * mlcp_rate, rng)

        # R4: ensamblaje actomiosina (A05/A06) y desensamblaje (A07/A08)
        am_on_P = np.minimum(self.pmlc2_P, self.act_f_P) * p.k_am_on
        am_on_D = np.minimum(self.pmlc2_D, self.act_f_D) * p.k_am_on
        n_am_on_P = np.minimum(np.minimum(self.pmlc2_P, self.act_f_P), _stoch_round(am_on_P, rng))
        n_am_on_D = np.minimum(np.minimum(self.pmlc2_D, self.act_f_D), _stoch_round(am_on_D, rng))
        self.pmlc2_P -= n_am_on_P; self.act_f_P -= n_am_on_P; self.am_P += n_am_on_P
        self.pmlc2_D -= n_am_on_D; self.act_f_D -= n_am_on_D; self.am_D += n_am_on_D

        # R6 (P02): relajación actomiosina proximal dependiente de E-cadherina / p190A
        am_off_rate_P = np.minimum(0.95, p.k_am_off + np.where(in_contact, p.k_relax_P * ecad_frac * p190_factor_P, 0.0))
        n_am_off_P = np.minimum(self.am_P, _stoch_round(self.am_P * am_off_rate_P, rng))
        n_am_off_D = np.minimum(self.am_D, _stoch_round(self.am_D * p.k_am_off, rng))
        self.am_P -= n_am_off_P; self.pmlc2_P += n_am_off_P; self.act_f_P += n_am_off_P
        self.am_D -= n_am_off_D; self.pmlc2_D += n_am_off_D; self.act_f_D += n_am_off_D

        # P03: redistribución cortical proximal -> distal cuando la célula está polarizada (conserva total celular)
        pol_active = (self.state == ST_POLAR) | (self.state == ST_IC) | (self.state == ST_COMMIT_IC)
        if np.any(pol_active):
            shift = np.where(pol_active, self.am_P * p.k_pol_shift, 0.0)
            self._transfer_exact(self.am_P, self.am_D, shift, rng)

        # A09: intercambio difusivo Cx_P <-> Cx_D
        diff_rho = np.minimum(self.rho_gdp_P, _stoch_round(self.rho_gdp_P * p.k_diff_cx, rng))
        self.rho_gdp_P -= diff_rho; self.rho_gdp_D += diff_rho
        diff_rho2 = np.minimum(self.rho_gdp_D, _stoch_round(self.rho_gdp_D * p.k_diff_cx, rng))
        self.rho_gdp_D -= diff_rho2; self.rho_gdp_P += diff_rho2

        # P04: carga de membrana (-1, 0, 1) según polarización P = T_D - T_P
        P_val = self.am_D - self.am_P
        self.charge = np.where(P_val > p.theta_P, 1, np.where(P_val < -p.theta_P, -1, 0))

    def _step_structure_and_fates(self, tick: int, t_assay_h: float, is_assay: bool) -> None:
        p = self.p
        rng = self.rng

        # H03: decaimiento periodo refractario post-escape
        self.refract = np.maximum(0, self.refract - 1)

        if not is_assay:
            return

        # ---- M1: C01 formación dinámica de contactos entre células libres sin vacuola activa ----
        free_idx = np.where((self.state == ST_FREE) & (self.refract == 0) & (self.hosting_count == 0))[0]
        if len(free_idx) >= 2:
            p_c = 1.0 - math.exp(-p.kappa_c * p.rho_dens)
            cand = free_idx[rng.random(len(free_idx)) < p_c]
            if len(cand) >= 2:
                rng.shuffle(cand)
                n_pairs = len(cand) // 2
                a = cand[:n_pairs]
                b = cand[n_pairs : 2 * n_pairs]
                self.state[a] = ST_CONTACT
                self.state[b] = ST_CONTACT
                self.partner[a] = b
                self.partner[b] = a
                self.contact_tick[a] = tick
                self.contact_tick[b] = tick
                self.streak_pol[a] = 0; self.streak_pol[b] = 0
                self.n_contacts_formed += n_pairs

        # ---- M1: C02 ruptura de contacto antes de polarizar ----
        c_idx = np.where(self.state == ST_CONTACT)[0]
        if len(c_idx):
            i_arr = c_idx[c_idx < self.partner[c_idx]]
            if len(i_arr):
                j_arr = self.partner[i_arr]
                A_pair = np.minimum(self.ecad_u[i_arr], self.ecad_u[j_arr])
                p_brk = p.p_break * np.maximum(0.0, 1.0 - A_pair / max(1.0, p.A_est))
                brk = rng.random(len(i_arr)) < p_brk
                bi, bj = i_arr[brk], j_arr[brk]
                if len(bi):
                    self.state[bi] = ST_FREE; self.state[bj] = ST_FREE
                    self.partner[bi] = -1; self.partner[bj] = -1
                    self.streak_pol[bi] = 0; self.streak_pol[bj] = 0

        # ---- M4: P01 transición E1 -> E2 tras adhesión sostenida ----
        c_idx = np.where(self.state == ST_CONTACT)[0]
        if len(c_idx):
            i_arr = c_idx[c_idx < self.partner[c_idx]]
            if len(i_arr):
                j_arr = self.partner[i_arr]
                adh_ok = (self.ecad_u[i_arr] >= p.theta_A) & (self.ecad_u[j_arr] >= p.theta_A)
                self.streak_pol[i_arr] = np.where(adh_ok, self.streak_pol[i_arr] + 1, 0)
                self.streak_pol[j_arr] = self.streak_pol[i_arr]
                go_pol = self.streak_pol[i_arr] >= p.tau_pol
                pi, pj = i_arr[go_pol], j_arr[go_pol]
                if len(pi):
                    self.state[pi] = ST_POLAR; self.state[pj] = ST_POLAR
                    self.streak_abort[pi] = 0; self.streak_abort[pj] = 0

        # ---- M5: Ro01 selección de rol IC vs HC (R5) ----
        P_all = (self.am_D - self.am_P).astype(np.float64)
        pol_idx = np.where(self.state == ST_POLAR)[0]
        if len(pol_idx):
            i_arr = pol_idx[pol_idx < self.partner[pol_idx]]
            if len(i_arr):
                j_arr = self.partner[i_arr]
                dm = P_all[i_arr] - P_all[j_arr]
                ic = np.where(dm >= 0, i_arr, j_arr)
                hc = np.where(dm >= 0, j_arr, i_arr)
                abs_dm = np.abs(dm)
                z = np.clip((abs_dm - p.theta_M) / max(0.5, p.w_M), -30.0, 30.0)
                # Compuerta mecánica basada en actomiosina distal real (sin hacks de y27_conc)
                td_gate = np.clip((self.am_D[ic] - p.td_min_role) / max(1.0, p.td_scale_role), 0.0, 1.0)
                p_role = p.p_role_max * td_gate / (1.0 + np.exp(-z))
                go_role = rng.random(len(i_arr)) < p_role
                ri, rh = ic[go_role], hc[go_role]
                if len(ri):
                    self.state[ri] = ST_IC
                    self.state[rh] = ST_HC
                    self.prog[ri] = 0.0
                    self.streak_abort[ri] = 0
                    self.streak_commit[ri] = 0
                    self.streak_e3[ri] = 0

        # ---- M5/M6: Progreso I01, retroceso I02, compromiso I03, cierre I04, aborto Ro02/I05 ----
        ic_idx = np.where((self.state == ST_IC) | (self.state == ST_COMMIT_IC))[0]
        if len(ic_idx):
            hc_idx = self.partner[ic_idx]
            T_D_ic = self.am_D[ic_idx].astype(np.float64)
            A_ic = self.ecad_u[ic_idx].astype(np.float64)
            T_hc = (self.am_P[hc_idx] + self.am_D[hc_idx]).astype(np.float64)
            D_hc = np.maximum(0.0, 1.0 - T_hc / max(1.0, p.T_ref))
            # I01: cuello de botella (T_D, A, D_hc) — Y27632 frena indirectamente al bajar T_D (sin hack extra)
            drive = p.k_prog * np.minimum(T_D_ic / max(1.0, p.m_TD), A_ic / max(1.0, p.u_A)) * np.maximum(0.10, D_hc)
            # I02: retroceso mecánico
            self.prog[ic_idx] = np.maximum(0.0, self.prog[ic_idx] + drive - p.k_rev * self.prog[ic_idx])

            # I03: compromiso irreversible
            uncomm = self.state[ic_idx] == ST_IC
            if np.any(uncomm):
                ui = ic_idx[uncomm]
                uh = hc_idx[uncomm]
                self.streak_commit[ui] = np.where(self.prog[ui] >= p.N_c, self.streak_commit[ui] + 1, 0)
                go_com = self.streak_commit[ui] >= p.tau_commit
                self.state[ui[go_com]] = ST_COMMIT_IC

                # Ro02: aborto de rol antes de compromiso
                dm_u = P_all[ui] - P_all[uh]
                self.streak_abort[ui] = np.where(
                    (self.state[ui] == ST_IC) & (dm_u < p.theta_abort),
                    self.streak_abort[ui] + 1, 0
                )
                go_ab = self.streak_abort[ui] >= p.tau_abort
                ai, ah = ui[go_ab], uh[go_ab]
                if len(ai):
                    self.state[ai] = ST_POLAR; self.state[ah] = ST_POLAR
                    self.prog[ai] = 0.0
                    self.streak_abort[ai] = 0; self.streak_e3[ai] = 0

                # I05: expiración de intento fallido (O09) si Prog permanece bajo
                still_ic = self.state[ui] == ST_IC
                su_i, su_h = ui[still_ic], uh[still_ic]
                self.streak_e3[su_i] = np.where(self.prog[su_i] < 1.0, self.streak_e3[su_i] + 1, 0)
                go_exp = self.streak_e3[su_i] >= p.tau_E3
                ei, eh = su_i[go_exp], su_h[go_exp]
                if len(ei):
                    self.state[ei] = ST_CONTACT; self.state[eh] = ST_CONTACT
                    self.prog[ei] = 0.0
                    self.streak_e3[ei] = 0
                    self.n_failed_attempts += len(ei)

                # Ro03 opcional (N3): inversión de rol antes de compromiso
                if p.enable_n2_n3 and p.p_swap > 0 and len(su_i):
                    sw = rng.random(len(su_i)) < p.p_swap
                    si, sh = su_i[sw], su_h[sw]
                    self.state[si] = ST_HC; self.state[sh] = ST_IC
                    self.prog[si] = 0.0; self.prog[sh] = 0.0

            # I04: cierre de vacuola e internalización efectiva (respeta profundidad máxima 1)
            ready = ic_idx[self.prog[ic_idx] >= p.N_int]
            for i in ready:
                h = int(self.partner[i])
                if (h < 0 or self.state[h] == ST_DEAD or self.state[h] == ST_IN_VAC
                        or self.hosting_count[i] > 0):
                    continue
                self.state[i] = ST_IN_VAC
                self.host_of[i] = h
                self.hosting_count[h] += 1
                self.partner[i] = -1
                self.partner[h] = -1
                self.state[h] = ST_FREE  # protegido de ser emparejado/engullido mientras hosting_count[h] > 0
                self.prog[i] = 0.0
                self.vac_age[i] = 0
                self.vac_mat[i] = False
                self.dec_token[i] = 0
                self.hid[i] = 0.0
                self.det[i] = 0.0
                self.int_tick[i] = tick
                ev_id = len(self.events_ic)
                self.events_ic.append(int(i))
                self.events_hc.append(h)
                self.events_t_int.append(tick)
                self.events_t_end.append(-1)
                self.events_fate.append(FATE_NONE)
                self.cell_active_event[i] = ev_id
                if self.record_gui and i < self.gui_max_cells and h < self.gui_max_cells:
                    self.gui_fates.append({"t": tick, "event": "internalization", "cell": f"C{i+1}", "other": f"C{h+1}"})

        # ---- M7 + M8: vacuola entótica, ficha única Dec (V08) y destinos competitivos ----
        inv_idx = np.where(self.state == ST_IN_VAC)[0]
        if len(inv_idx):
            self.vac_age[inv_idx] += 1
            # V01 + V08: maduración temprana y emisión única de la ficha de decisión Dec
            newly_mat = (~self.vac_mat[inv_idx]) & (self.vac_age[inv_idx] >= p.tau_mat)
            if np.any(newly_mat):
                nm_idx = inv_idx[newly_mat]
                self.vac_mat[nm_idx] = True
                self.dec_token[nm_idx] = 1
            # Solo compiten por destino las células maduras con ficha Dec == 1
            mat_idx = inv_idx[self.vac_mat[inv_idx] & (self.dec_token[inv_idx] == 1)]
            if len(mat_idx):
                hosts = self.host_of[mat_idx]
                # V09 (opcional N3): modulación lisosomal por Narciclasina (kappa_L=0 en N1!)
                narc_lys_mod = 1.0 + p.kappa_L * self.narc_conc
                # V02-V04: provisión y hidrólisis vacuolar
                lys_avail = self.lys[hosts].astype(np.float64) * narc_lys_mod
                self.hid[mat_idx] = np.maximum(
                    0.0, self.hid[mat_idx] + p.k_hyd_vac * (lys_avail / max(1.0, p.lys_init)) - p.k_hyd_deg * self.hid[mat_idx]
                )
                # F01: riesgo de muerte modulado por hidrólisis + acumulación continua de daño `det`
                q_hid = np.clip(self.hid[mat_idx] / 1.5, 0.25, 2.0)
                self.det[mat_idx] += p.h_m_death * q_hid
                p_d = 1.0 - np.exp(-p.h_m_death * q_hid)
                p_r = 1.0 - math.exp(-p.h_r_rel)
                p_v = 1.0 - math.exp(-p.h_d_div)
                u = rng.random(len(mat_idx))

                for k_local, ci in enumerate(mat_idx):
                    ev_id = int(self.cell_active_event[ci])
                    h = int(self.host_of[ci])
                    r_u = float(u[k_local])
                    if r_u < p_d[k_local]:
                        # F02 -> F08 -> H02: consume Dec, muerte entótica y disolución Φ
                        self.dec_token[ci] = 0
                        self.hosting_count[h] = max(0, self.hosting_count[h] - 1)
                        self.state[ci] = ST_DEAD
                        self.host_of[ci] = -1
                        self.cell_active_event[ci] = -1
                        self.events_fate[ev_id] = FATE_DEATH
                        self.events_t_end[ev_id] = tick
                        if self.record_gui and ci < self.gui_max_cells:
                            self.gui_fates.append({"t": tick, "event": "death_internal", "cell": f"C{ci+1}", "other": f"C{h+1}"})
                    elif r_u < p_d[k_local] + p_r:
                        # F03 -> F10: consume Dec, liberación/escape + periodo refractario Li
                        self.dec_token[ci] = 0
                        self.hosting_count[h] = max(0, self.hosting_count[h] - 1)
                        self.state[ci] = ST_FREE
                        self.host_of[ci] = -1
                        self.refract[ci] = p.tau_ref
                        self.cell_active_event[ci] = -1
                        self.events_fate[ev_id] = FATE_RELEASE
                        self.events_t_end[ev_id] = tick
                        if self.record_gui and ci < self.gui_max_cells:
                            self.gui_fates.append({"t": tick, "event": "release", "cell": f"C{ci+1}", "other": f"C{h+1}"})
                    elif r_u < p_d[k_local] + p_r + p_v:
                        # F07: consume Dec, división intravacuolar (sin expandir N en modo N1)
                        self.dec_token[ci] = 0
                        self.hosting_count[h] = max(0, self.hosting_count[h] - 1)
                        self.events_fate[ev_id] = FATE_DIVISION
                        self.events_t_end[ev_id] = tick
                        self.cell_active_event[ci] = -1
                        self.state[ci] = ST_FREE
                        self.host_of[ci] = -1
                        self.refract[ci] = p.tau_ref
                        if self.record_gui and ci < self.gui_max_cells:
                            self.gui_fates.append({"t": tick, "event": "division", "cell": f"C{ci+1}", "other": f"C{h+1}"})

    def _snapshot_gui(self, tick: int) -> None:
        m_n = min(self.N, self.gui_max_cells)
        parents: dict[str, str | None] = {"Env": None}
        objects: dict[str, dict[str, int]] = {}
        charges: dict[str, int] = {}
        cell_meta: dict[str, dict] = {}
        contacts: list[list[str]] = []
        seen_links: set[tuple[str, str]] = set()
        events_now: list[dict] = []

        st_labels = {
            0: "E0_Libre",
            1: "E1_Contacto",
            2: "E2_Polarizada",
            3: "E3_IC",
            4: "E3_HC",
            5: "E3_Commit_IC",
            6: "E4_Interna",
            7: "Muerta",
        }
        # Map actual constants dynamically from module globals
        st_map = {
            ST_FREE: "E0",
            ST_CONTACT: "E1",
            ST_POLAR: "E2",
            ST_IC: "E3",
            ST_HC: "E3",
            ST_COMMIT_IC: "E3",
            ST_IN_VAC: "E4",
            ST_DEAD: "Muerta",
        }
        role_map = {
            ST_IC: "IC",
            ST_COMMIT_IC: "IC",
            ST_HC: "HC",
            ST_IN_VAC: "Interna",
            ST_DEAD: "Muerta",
        }

        # Environment pharmacology tokens (decimas de uM for Narc_e to stay integer-clean)
        env_objs: dict[str, int] = {}
        if self.narc_conc > 0:
            env_objs["Narc_e"] = int(round(self.narc_conc * 10.0))
        if self.y27_conc > 0:
            env_objs["Y27_e"] = int(round(self.y27_conc * 10.0))
        if env_objs:
            objects["Env"] = env_objs

        for i in range(m_n):
            si = int(self.state[i])
            if si == ST_DEAD:
                continue
            cname = f"C{i+1}"
            px_name = f"{cname}_Cx_P"
            dx_name = f"{cname}_Cx_D"
            hi = int(self.host_of[i])
            if si == ST_IN_VAC and 0 <= hi < m_n and int(self.state[hi]) != ST_DEAD:
                vname = f"C{hi+1}_Vac"
                parents[vname] = f"C{hi+1}"
                parents[cname] = vname
                objects[vname] = {
                    "Mat": int(self.vac_mat[i]),
                    "Lys": int(self.lys[hi]),
                    "Hid": int(round(float(self.hid[i]) * 10.0)),
                }
            else:
                parents[cname] = "Env"

            parents[px_name] = cname
            parents[dx_name] = cname

            # Subcompartment Cx_P
            objects[px_name] = {
                "RhoA_GDP": int(self.rho_gdp_P[i]),
                "RhoA_GTP": int(self.rho_gtp_P[i]),
                "ROCK_i": int(self.rock_i_P[i]),
                "ROCK_a": int(self.rock_a_P[i]),
                "ROCK_a_Y": int(self.rock_y_P[i]),
                "MLC2": int(self.mlc2_P[i]),
                "pMLC2": int(self.pmlc2_P[i]),
                "Actina_f": int(self.act_f_P[i]),
                "Actomiosina": int(self.am_P[i]),
                "Ecad_f": int(self.ecad_f[i]),
                "Ecad_u": int(self.ecad_u[i]),
                "GAP_a": int(self.gap_a[i]),
            }
            # Subcompartment Cx_D
            objects[dx_name] = {
                "RhoA_GDP": int(self.rho_gdp_D[i]),
                "RhoA_GTP": int(self.rho_gtp_D[i]),
                "ROCK_i": int(self.rock_i_D[i]),
                "ROCK_a": int(self.rock_a_D[i]),
                "ROCK_a_Y": int(self.rock_y_D[i]),
                "MLC2": int(self.mlc2_D[i]),
                "pMLC2": int(self.pmlc2_D[i]),
                "Actina_f": int(self.act_f_D[i]),
                "Actomiosina": int(self.am_D[i]),
                "GAP_a": int(self.gap_a[i]),
            }
            # Cell-level summary state objects
            st_code = st_map.get(si, "E0")
            c_objs = {
                st_code: 1,
                "Prog": int(round(float(self.prog[i]))),
                "Dec": int(self.dec_token[i]),
                "Det": int(round(float(self.det[i]) * 10.0)),
                "Li": int(1 if self.refract[i] > 0 else 0),
                "GEF_a": int(self.gef_a[i]),
            }
            if role_map.get(si) in ("IC", "HC"):
                c_objs[role_map[si]] = 1
            if si == ST_COMMIT_IC:
                c_objs["Com"] = 1
            objects[cname] = {k: v for k, v in c_objs.items() if v > 0}

            if self.charge[i] != 0:
                charges[cname] = int(self.charge[i])

            P_val = float(self.am_D[i] - self.am_P[i])
            T_val = float(self.am_D[i] + self.am_P[i])
            pm_tot = int(self.pmlc2_P[i] + self.pmlc2_D[i] + self.am_P[i] + self.am_D[i])
            pi = int(self.partner[i])
            dM_val = 0.0
            if 0 <= pi < self.N and ST_CONTACT <= si <= ST_COMMIT_IC:
                P_part = float(self.am_D[pi] - self.am_P[pi])
                dM_val = abs(P_val - P_part)
                if pi < m_n and int(self.state[pi]) != ST_DEAD:
                    pair = tuple(sorted((cname, f"C{pi+1}")))
                    if pair not in seen_links:
                        seen_links.add(pair)
                        contacts.append(list(pair))
                        self.gui_links.setdefault(pair, tick)

            role_str = role_map.get(si, "Huésped" if self.hosting_count[i] > 0 else "Libre")
            cell_meta[cname] = {
                "state": st_code,
                "role": role_str,
                "pmlc2": pm_tot,
                "P": round(P_val, 2),
                "T": round(T_val, 2),
                "dM": round(dM_val, 2),
                "A": int(self.ecad_u[i]),
                "inv": {
                    "RhoA": [int(self.rho_gdp_P[i] + self.rho_gdp_D[i] + self.rho_gtp_P[i] + self.rho_gtp_D[i]), int(self.inv_rho[i])],
                    "ROCK": [int(self.rock_i_P[i] + self.rock_i_D[i] + self.rock_a_P[i] + self.rock_a_D[i] + self.rock_y_P[i] + self.rock_y_D[i]), int(self.inv_rock[i])],
                    "MLC2": [int(self.mlc2_P[i] + self.mlc2_D[i] + self.pmlc2_P[i] + self.pmlc2_D[i] + self.am_P[i] + self.am_D[i]), int(self.inv_mlc[i])],
                    "Actina": [int(self.act_f_P[i] + self.act_f_D[i] + self.am_P[i] + self.am_D[i]), int(self.inv_act[i])],
                },
            }

        # Derive discrete structural/state events from diff against previous frame + fates
        fates_now = [f for f in self.gui_fates if f["t"] == tick]
        if self.gui_prev_state is not None:
            for i in range(m_n):
                s_old = int(self.gui_prev_state[i])
                s_new = int(self.state[i])
                if s_old == s_new:
                    continue
                cname = f"C{i+1}"
                pi = int(self.partner[i])
                pname = f"C{pi+1}" if 0 <= pi < m_n else ""
                hi = int(self.host_of[i])
                hname = f"C{hi+1}" if 0 <= hi < m_n else ""
                if s_old == ST_FREE and s_new == ST_CONTACT:
                    events_now.append({
                        "membrane": cname, "rule": "C01_contact", "times": 1,
                        "consumed": [{"at": cname, "obj": "E0", "n": 1}],
                        "produced": [{"at": cname, "obj": "E1", "n": 1, "due": tick}],
                        "partners": [pname] if pname else [],
                        "actions": [f"contact {cname} ↔ {pname}"] if pname else ["contact"],
                    })
                elif s_old == ST_CONTACT and s_new == ST_FREE:
                    events_now.append({
                        "membrane": cname, "rule": "C02_uncontact", "times": 1,
                        "consumed": [{"at": cname, "obj": "E1", "n": 1}],
                        "produced": [{"at": cname, "obj": "E0", "n": 1, "due": tick}],
                        "partners": [], "actions": ["uncontact"],
                    })
                elif s_old == ST_CONTACT and s_new == ST_POLAR:
                    events_now.append({
                        "membrane": cname, "rule": "P01_polarize", "times": 1,
                        "consumed": [{"at": cname, "obj": "E1", "n": 1}],
                        "produced": [{"at": cname, "obj": "E2", "n": 1, "due": tick}],
                        "partners": [pname] if pname else [],
                        "actions": [f"carga {cname}→{int(self.charge[i])}"],
                    })
                elif s_old == ST_POLAR and s_new in (ST_IC, ST_HC):
                    tok = "IC" if s_new == ST_IC else "HC"
                    events_now.append({
                        "membrane": cname, "rule": "Ro01_role_assign", "times": 1,
                        "consumed": [{"at": cname, "obj": "E2", "n": 1}],
                        "produced": [{"at": cname, "obj": "E3", "n": 1, "due": tick}, {"at": cname, "obj": tok, "n": 1, "due": tick}],
                        "partners": [pname] if pname else [],
                        "actions": [f"rol asignado: {tok}"],
                    })
                elif s_old == ST_IC and s_new == ST_COMMIT_IC:
                    events_now.append({
                        "membrane": cname, "rule": "I03_commit", "times": 1,
                        "consumed": [],
                        "produced": [{"at": cname, "obj": "Com", "n": 1, "due": tick}],
                        "partners": [], "actions": ["compromiso entótico"],
                    })
                elif s_old in (ST_IC, ST_HC) and s_new == ST_POLAR:
                    events_now.append({
                        "membrane": cname, "rule": "Ro02_abort", "times": 1,
                        "consumed": [{"at": cname, "obj": "E3", "n": 1}],
                        "produced": [{"at": cname, "obj": "E2", "n": 1, "due": tick}],
                        "partners": [], "actions": ["aborto de rol"],
                    })
                elif s_old in (ST_IC, ST_HC) and s_new == ST_CONTACT:
                    events_now.append({
                        "membrane": cname, "rule": "I05_expire", "times": 1,
                        "consumed": [{"at": cname, "obj": "E3", "n": 1}],
                        "produced": [{"at": cname, "obj": "E1", "n": 1, "due": tick}],
                        "partners": [], "actions": ["intento expirado (O09)"],
                    })
                elif s_new == ST_IN_VAC and s_old != ST_IN_VAC:
                    events_now.append({
                        "membrane": cname, "rule": "I04_internalize", "times": 1,
                        "consumed": [{"at": cname, "obj": "Prog", "n": int(round(self.p.N_int))}],
                        "produced": [{"at": cname, "obj": "E4", "n": 1, "due": tick}],
                        "partners": [hname] if hname else [],
                        "actions": [f"engulf {cname} → {hname}_Vac"] if hname else ["engulf"],
                    })
                elif s_old == ST_IN_VAC and s_new == ST_DEAD:
                    events_now.append({
                        "membrane": cname, "rule": "F02_commit_death", "times": 1,
                        "consumed": [{"at": cname, "obj": "Dec", "n": 1}, {"at": cname, "obj": "Det", "n": 1}],
                        "produced": [{"at": cname, "obj": "Res", "n": 1, "due": tick}],
                        "partners": [], "actions": [f"disuelve {cname} (entosis letal)"],
                    })
                elif s_old == ST_IN_VAC and s_new == ST_FREE:
                    f_ev = next((f["event"] for f in fates_now if f["cell"] == cname), "release")
                    rname = "F07_division" if f_ev == "division" else "F03_release"
                    events_now.append({
                        "membrane": cname, "rule": rname, "times": 1,
                        "consumed": [{"at": cname, "obj": "E4", "n": 1}, {"at": cname, "obj": "Dec", "n": 1}],
                        "produced": [{"at": cname, "obj": "E0", "n": 1, "due": tick}, {"at": cname, "obj": "Li", "n": 1, "due": tick}],
                        "partners": [], "actions": [f"engulf {cname} → Env ({f_ev})"],
                    })

        # Also record pharmacological rules when active at tick 1
        if tick == 1 and self.p.narc_uM > 0:
            n_rule = {"M-N1": "Ph01_Narc", "M-N2": "Ph02_GEF_act", "M-N3": "Ph03_p190A_inh"}.get(self.p.narc_mech, "Ph01_Narc")
            events_now.append({
                "membrane": "Env", "rule": n_rule, "times": 1,
                "consumed": [], "produced": [{"at": "Env", "obj": "Narc_e", "n": int(round(self.p.narc_uM * 10)), "due": tick}],
                "partners": [], "actions": [f"dosis Narc={self.p.narc_uM} uM ({self.p.narc_mech}, {self.p.decay_hyp})"],
            })
        if tick == 1 and self.p.y27632 > 0:
            events_now.append({
                "membrane": "Env", "rule": "R12_Y27632", "times": 1,
                "consumed": [], "produced": [{"at": "Env", "obj": "Y27_e", "n": int(round(self.p.y27632 * 10)), "due": tick}],
                "partners": [], "actions": [f"dosis Y-27632={self.p.y27632}"],
            })

        # Track newly observed rule usage across frames
        if self.gui_prev_state is None:
            self.gui_prev_state = self.state[:m_n].copy()
        else:
            self.gui_prev_state[:] = self.state[:m_n]

        self.gui_frames.append({
            "t": tick,
            "t_h": round(tick * (self.p.dt_min / 60.0), 3),
            "parents": parents,
            "objects": objects,
            "charges": charges,
            "cell_meta": cell_meta,
            "contacts": contacts,
            "pending": [],
            "events": events_now,
            "fates": [{k: f[k] for k in ("event", "cell", "other")} for f in fates_now],
        })

    def run(self) -> RunResult:
        p = self.p
        dt_h = p.dt_min / 60.0
        n_warm = int(round(p.warmup_hours / dt_h))
        n_assay = int(round(p.assay_hours / dt_h))

        # 1) Fase de calentamiento sin fármacos ni contactos (equilibrio basal)
        for w in range(n_warm):
            self._step_signaling(0.0, is_assay=False)
            self._step_structure_and_fates(0, 0.0, is_assay=False)
            if w == n_warm - 1:
                alive = self.state != ST_DEAD
                self.veh_baseline_pmlc2 = float(self._pmlc2_tot()[alive].mean())

        ref_pmlc2 = self.veh_pmlc2_ref if (self.veh_pmlc2_ref is not None and self.veh_pmlc2_ref > 0) else self.veh_baseline_pmlc2
        if ref_pmlc2 is None or ref_pmlc2 <= 0:
            ref_pmlc2 = 1.0

        times_h = np.zeros(n_assay + 1, dtype=np.float64)
        ent_curve = np.zeros(n_assay + 1, dtype=np.float64)
        pmlc2_rel = np.zeros(n_assay + 1, dtype=np.float64)
        pmlc2_abs = np.zeros(n_assay + 1, dtype=np.float64)
        mean_P = np.zeros(n_assay + 1, dtype=np.float64)
        mean_dM = np.zeros(n_assay + 1, dtype=np.float64)
        mean_A = np.zeros(n_assay + 1, dtype=np.float64)
        mean_T = np.zeros(n_assay + 1, dtype=np.float64)
        contacts_c = np.zeros(n_assay + 1, dtype=np.float64)
        failed_c = np.zeros(n_assay + 1, dtype=np.float64)

        def _rec(idx: int):
            alive = self.state != ST_DEAD
            pm = float(self._pmlc2_tot()[alive].mean()) if np.any(alive) else 0.0
            P_all = (self.am_D - self.am_P).astype(np.float64)
            T_all = (self.am_D + self.am_P).astype(np.float64)
            pmlc2_abs[idx] = pm
            pmlc2_rel[idx] = 100.0 * pm / ref_pmlc2
            ent_curve[idx] = 100.0 * len(self.events_ic) / float(self.N)
            mean_P[idx] = float(P_all[alive].mean()) if np.any(alive) else 0.0
            paired = np.where((self.state >= ST_CONTACT) & (self.state <= ST_COMMIT_IC))[0]
            mean_dM[idx] = float(np.abs(P_all[paired] - P_all[self.partner[paired]]).mean()) if len(paired) else 0.0
            mean_A[idx] = float(self.ecad_u[alive].mean()) if np.any(alive) else 0.0
            mean_T[idx] = float(T_all[alive].mean()) if np.any(alive) else 0.0
            contacts_c[idx] = float(np.sum((self.state >= ST_CONTACT) & (self.state <= ST_COMMIT_IC)) // 2)
            failed_c[idx] = float(self.n_failed_attempts)

        _rec(0)
        if self.record_gui:
            self._snapshot_gui(0)

        # 2) Ensayo principal (24 h = 144 ticks)
        for tick in range(1, n_assay + 1):
            t_h = tick * dt_h
            times_h[tick] = t_h
            self._step_signaling(t_h, is_assay=True)
            self._step_structure_and_fates(tick, t_h, is_assay=True)
            self._check_invariants(tick)
            _rec(tick)
            if self.record_gui:
                self._snapshot_gui(tick)

        # Resumen de destinos (O05)
        n_ev = len(self.events_fate)
        fates_arr = np.array(self.events_fate, dtype=np.int64) if n_ev else np.array([], dtype=np.int64)
        f_counts = {
            "Death": int(np.sum(fates_arr == FATE_DEATH)),
            "Release": int(np.sum(fates_arr == FATE_RELEASE)),
            "Division": int(np.sum(fates_arr == FATE_DIVISION)),
            "NoChange": int(np.sum(fates_arr == FATE_NONE)),
        }
        denom = float(n_ev) if n_ev > 0 else 1.0
        f_pct = {k: 100.0 * v / denom for k, v in f_counts.items()}
        if n_ev > 0 and abs(sum(f_pct.values()) - 100.0) > 1e-6:
            self.inv_violations += 1
            self.violation_details.append("O05 no suma 100%")

        t_int_h = np.array(self.events_t_int, dtype=np.float64) * dt_h
        vac_dur = np.array(
            [((t1 if t1 >= 0 else n_assay) - t0) * dt_h for t0, t1 in zip(self.events_t_int, self.events_t_end)],
            dtype=np.float64,
        )

        # Valores de pMLC2 en los 5 tiempos experimentales D3 (0, 2, 4, 6, 16 h)
        pmlc2_at = {
            h: float(pmlc2_rel[min(n_assay, max(0, int(round(h / dt_h))))])
            for h in (0.0, 2.0, 4.0, 6.0, 16.0)
        }

        _sci_curves = {
            'times_h': [round(float(x), 3) for x in times_h],
            'entosis_pct': [round(float(x), 3) for x in ent_curve],
            'pmlc2_rel': [round(float(x), 3) for x in pmlc2_rel],
            'mean_P': [round(float(x), 3) for x in mean_P],
            'mean_dM': [round(float(x), 3) for x in mean_dM],
            'mean_A': [round(float(x), 3) for x in mean_A],
            'mean_T': [round(float(x), 3) for x in mean_T],
            'active_contacts': [int(x) for x in contacts_c],
            'failed_attempts': [int(x) for x in failed_c],
        }
        rec_dict = self._build_recording(n_assay, _sci_curves, f_counts, f_pct) if self.record_gui else None

        return RunResult(
            params=p,
            times_h=times_h,
            entosis_pct_curve=ent_curve,
            pmlc2_rel_curve=pmlc2_rel,
            pmlc2_abs_curve=pmlc2_abs,
            mean_P_curve=mean_P,
            mean_dM_curve=mean_dM,
            mean_A_curve=mean_A,
            mean_T_curve=mean_T,
            active_contacts_curve=contacts_c,
            failed_attempts_curve=failed_c,
            entosis_pct_final=float(ent_curve[-1]),
            n_entosis_events=n_ev,
            n_failed_attempts=self.n_failed_attempts,
            n_contacts_formed=self.n_contacts_formed,
            fates_counts=f_counts,
            fates_pct=f_pct,
            time_to_int_h=t_int_h,
            vac_duration_h=vac_dur,
            invariants_ok=(self.inv_violations == 0),
            invariant_violations=self.inv_violations,
            violation_details=self.violation_details,
            recording=rec_dict,
            pmlc2_at_hours=pmlc2_at,
        )

    def _build_recording(self, n_assay: int, res_curves: dict | None = None,
                         f_counts: dict | None = None, f_pct: dict | None = None) -> dict:
        from .data_loader import load_datasets
        from .rules_catalog import RULES_CATALOG

        cat_by_id = {r.id: r for r in RULES_CATALOG}
        m_n = min(self.N, self.gui_max_cells)
        cols = max(1, int(math.ceil(math.sqrt(m_n))))

        def _mk_rdef(rid: str, rname: str, owner: str, cat_id: str, text: str, cond: str,
                     inputs: list, outputs: list, gates: list, acts: list, weight: float = 1.0) -> dict:
            sp = cat_by_id.get(cat_id)
            return {
                "name": rname,
                "owner": owner,
                "text": text,
                "cond": cond,
                "weight": weight,
                "delay": 0,
                "catalog_id": cat_id,
                "module": sp.module if sp else "—",
                "level": sp.level if sp else "N1",
                "kind": sp.kind if sp else "RP",
                "param": sp.param if sp else "—",
                "conserves": list(sp.conserves) if sp else [],
                "io": {"inputs": inputs, "outputs": outputs, "gates": gates, "acts": acts},
            }

        rule_defs = {
            "r_env_narc": _mk_rdef(
                "r_env_narc",
                {"M-N1": "Ph01_Narc", "M-N2": "Ph02_GEF_act", "M-N3": "Ph03_p190A_inh"}.get(self.p.narc_mech, "Ph01_Narc"),
                "Env",
                {"M-N1": "Ph01", "M-N2": "Ph02", "M-N3": "Ph03"}.get(self.p.narc_mech, "Ph01"),
                "Narc_e → RhoA_GTP / GEF_a / ⊣ GAP_a",
                f"Narc_uM = {self.p.narc_uM} ({self.p.decay_hyp})",
                [{"loc": "Env", "obj": "Narc_e", "n": 1}],
                [{"loc": "Cx_P", "obj": "RhoA_GTP", "n": 1}],
                [], [f"mecanismo {self.p.narc_mech}"], weight=self.p.k_narc,
            ),
            "r_env_y27": _mk_rdef(
                "r_env_y27", "R12_Y27632", "Env", "R12",
                "Y27_e + ROCK_a → ROCK_a_Y",
                f"y27632 = {self.p.y27632}",
                [{"loc": "Cx_P", "obj": "ROCK_a", "n": 1}],
                [{"loc": "Cx_P", "obj": "ROCK_a_Y", "n": 1}],
                [{"loc": "Env", "obj": "Y27_e", "min": 1, "max": None}],
                ["inhibe ROCK1 (epistasis D2)"], weight=self.p.y27_potency,
            ),
            "r_c01": _mk_rdef(
                "r_c01", "C01_contact", "Cell", "C01",
                "E0 + E0' → E1 + E1' | contact",
                "par libre y no refractario (Li=0)",
                [{"loc": "Cell", "obj": "E0", "n": 1}],
                [{"loc": "Cell", "obj": "E1", "n": 1}],
                [{"loc": "Cell", "obj": "Li", "min": 0, "max": 0}],
                ["contact"], weight=self.p.kappa_c,
            ),
            "r_c02": _mk_rdef(
                "r_c02", "C02_uncontact", "Cell", "C02",
                "E1 + E1' → E0 + E0' | uncontact",
                f"A < {self.p.theta_A}",
                [{"loc": "Cell", "obj": "E1", "n": 1}],
                [{"loc": "Cell", "obj": "E0", "n": 1}],
                [], ["uncontact"], weight=self.p.p_break,
            ),
            "r_p01": _mk_rdef(
                "r_p01", "P01_polarize", "Cell", "P01",
                "E1 + E1' → E2 + E2' | carga",
                f"A ≥ {self.p.theta_A} ({self.p.tau_pol} ticks)",
                [{"loc": "Cell", "obj": "E1", "n": 1}],
                [{"loc": "Cell", "obj": "E2", "n": 1}],
                [], ["carga Cell→±1"], weight=0.5,
            ),
            "r_ro01": _mk_rdef(
                "r_ro01", "Ro01_role_assign", "Cell", "Ro01",
                "E2 + E2' → E3+IC + E3'+HC",
                f"ΔM > {self.p.theta_M} y T_D > {self.p.td_min_role}",
                [{"loc": "Cell", "obj": "E2", "n": 1}],
                [{"loc": "Cell", "obj": "E3", "n": 1}, {"loc": "Cell", "obj": "IC", "n": 1}],
                [], ["registra role_assign"], weight=self.p.p_role_max,
            ),
            "r_ro02": _mk_rdef(
                "r_ro02", "Ro02_abort", "Cell", "Ro02",
                "E3+IC + E3'+HC → E2 + E2'",
                f"ΔM < {self.p.theta_abort} ({self.p.tau_abort} ticks)",
                [{"loc": "Cell", "obj": "E3", "n": 1}],
                [{"loc": "Cell", "obj": "E2", "n": 1}],
                [], ["aborto"], weight=0.6,
            ),
            "r_i03": _mk_rdef(
                "r_i03", "I03_commit", "Cell", "I03",
                "IC + Prog≥N_c → IC + Com",
                f"Prog ≥ {self.p.N_c} ({self.p.tau_commit} ticks)",
                [], [{"loc": "Cell", "obj": "Com", "n": 1}],
                [{"loc": "Cell", "obj": "Prog", "min": int(round(self.p.N_c)), "max": None}],
                ["compromiso"], weight=1.0,
            ),
            "r_i04": _mk_rdef(
                "r_i04", "I04_internalize", "Cell", "I04",
                "E3+IC+Com+Prog + E3'+HC → E4 + Vac | engulf",
                f"Prog ≥ {self.p.N_int}",
                [{"loc": "Cell", "obj": "Prog", "n": int(round(self.p.N_int))}],
                [{"loc": "Cell", "obj": "E4", "n": 1}],
                [{"loc": "Cell", "obj": "Com", "min": 1, "max": None}],
                ["engulf → Vacuole", "registra internalization"], weight=1.0,
            ),
            "r_i05": _mk_rdef(
                "r_i05", "I05_expire", "Cell", "I05",
                "E3+IC + E3'+HC → E1 + E1' | uncontact",
                f"Prog=0 sostenido ({self.p.tau_E3} ticks)",
                [{"loc": "Cell", "obj": "E3", "n": 1}],
                [{"loc": "Cell", "obj": "E1", "n": 1}],
                [], ["uncontact"], weight=0.5,
            ),
            "r_f02": _mk_rdef(
                "r_f02", "F02_commit_death", "Cell", "F02",
                "E4 + Dec + Det → Res | disuelve",
                "Vac madura (V08 emite Dec)",
                [{"loc": "Cell", "obj": "Dec", "n": 1}, {"loc": "Cell", "obj": "Det", "n": 1}],
                [{"loc": "Cell", "obj": "Res", "n": 1}],
                [{"loc": "Cell", "obj": "E4", "min": 1, "max": None}],
                ["disuelve Cell", "registra death_internal"], weight=self.p.h_m_death,
            ),
            "r_f03": _mk_rdef(
                "r_f03", "F03_release", "Cell", "F03",
                "E4 + Dec → E0 + Li | engulf → Env",
                "Vac madura (compite por Dec)",
                [{"loc": "Cell", "obj": "E4", "n": 1}, {"loc": "Cell", "obj": "Dec", "n": 1}],
                [{"loc": "Cell", "obj": "E0", "n": 1}, {"loc": "Cell", "obj": "Li", "n": 1}],
                [], ["engulf → Env", "registra release"], weight=self.p.h_r_rel,
            ),
            "r_f07": _mk_rdef(
                "r_f07", "F07_division", "Cell", "F07",
                "E4 + Dec → E0 + Li | división intravacuolar",
                "Vac madura (compite por Dec)",
                [{"loc": "Cell", "obj": "E4", "n": 1}, {"loc": "Cell", "obj": "Dec", "n": 1}],
                [{"loc": "Cell", "obj": "E0", "n": 1}, {"loc": "Cell", "obj": "Li", "n": 1}],
                [], ["registra division"], weight=self.p.h_d_div,
            ),
            "r_cxp_rho": _mk_rdef(
                "r_cxp_rho", "R01_R03_RhoA_cycle_P", "Cx_P", "R01",
                "RhoA_GDP ⇄ RhoA_GTP (GEF/GAP/p190A)",
                "conserva RhoA_tot",
                [{"loc": "Cx_P", "obj": "RhoA_GDP", "n": 1}],
                [{"loc": "Cx_P", "obj": "RhoA_GTP", "n": 1}],
                [], [], weight=self.p.k_gef_P,
            ),
            "r_cxp_am": _mk_rdef(
                "r_cxp_am", "A01_A05_Contractilidad_P", "Cx_P", "A01",
                "MLC2 → pMLC2 + Actina_f ⇄ Actomiosina",
                "catalizado por ROCK_a; conserva MLC2/Actina",
                [{"loc": "Cx_P", "obj": "MLC2", "n": 1}, {"loc": "Cx_P", "obj": "Actina_f", "n": 1}],
                [{"loc": "Cx_P", "obj": "pMLC2", "n": 1}, {"loc": "Cx_P", "obj": "Actomiosina", "n": 1}],
                [{"loc": "Cx_P", "obj": "ROCK_a", "min": 1, "max": None}],
                [], weight=self.p.k_mlc_P,
            ),
            "r_cxd_rho": _mk_rdef(
                "r_cxd_rho", "R02_R04_RhoA_cycle_D", "Cx_D", "R02",
                "RhoA_GDP ⇄ RhoA_GTP (distal)",
                "conserva RhoA_tot",
                [{"loc": "Cx_D", "obj": "RhoA_GDP", "n": 1}],
                [{"loc": "Cx_D", "obj": "RhoA_GTP", "n": 1}],
                [], [], weight=self.p.k_gef_D,
            ),
            "r_cxd_am": _mk_rdef(
                "r_cxd_am", "A02_A06_Contractilidad_D", "Cx_D", "A02",
                "MLC2 → pMLC2 + Actina_f ⇄ Actomiosina",
                "catalizado por ROCK_a; conserva MLC2/Actina",
                [{"loc": "Cx_D", "obj": "MLC2", "n": 1}, {"loc": "Cx_D", "obj": "Actina_f", "n": 1}],
                [{"loc": "Cx_D", "obj": "pMLC2", "n": 1}, {"loc": "Cx_D", "obj": "Actomiosina", "n": 1}],
                [{"loc": "Cx_D", "obj": "ROCK_a", "min": 1, "max": None}],
                [], weight=self.p.k_mlc_D,
            ),
            "r_vac_mat": _mk_rdef(
                "r_vac_mat", "V01_V08_Maduracion_Dec", "Vacuole", "V08",
                "Mat + Lys → Hid → Det (emite Dec único, N3)",
                f"E4 sostenida ({self.p.tau_mat} ticks)",
                [{"loc": "Vacuole", "obj": "Lys", "n": 1}],
                [{"loc": "Vacuole", "obj": "Hid", "n": 1}, {"loc": "Cell", "obj": "Dec", "n": 1}],
                [{"loc": "Cell", "obj": "E4", "min": 1, "max": None}],
                ["emite ficha Dec (V08)"], weight=self.p.k_hyd_vac,
            ),
        }

        cell_rules = ["r_c01", "r_c02", "r_p01", "r_ro01", "r_ro02", "r_i03", "r_i04", "r_i05", "r_f02", "r_f03", "r_f07"]
        cxp_rules = ["r_cxp_rho", "r_cxp_am"]
        cxd_rules = ["r_cxd_rho", "r_cxd_am"]
        vac_rules = ["r_vac_mat"]

        membranes = {"Env": {"type": None, "rules": ["r_env_narc", "r_env_y27"]}}
        layout = {}
        for i in range(m_n):
            cname = f"C{i+1}"
            membranes[cname] = {"type": "Cell", "rules": list(cell_rules)}
            membranes[f"{cname}_Cx_P"] = {"type": "Cx_P", "rules": list(cxp_rules)}
            membranes[f"{cname}_Cx_D"] = {"type": "Cx_D", "rules": list(cxd_rules)}
            membranes[f"{cname}_Vac"] = {"type": "Vacuole", "rules": list(vac_rules)}
            layout[cname] = [i % cols, i // cols]

        counts: dict[str, int] = {}
        for f in self.gui_fates:
            counts[f["event"]] = counts.get(f["event"], 0) + 1

        try:
            targets = load_datasets()["targets"]
        except Exception:
            targets = {}

        return {
            "name": f"Entosis_v3_fast_{self.p.decay_hyp}_{self.p.narc_mech}",
            "mode": "fast",
            "dt_min": self.p.dt_min,
            "warmup_hours": self.p.warmup_hours,
            "assay_hours": self.p.assay_hours,
            "max_steps": n_assay,
            "seed": self.p.seed,
            "n_cells_stat": self.N,
            "gui_max_cells": m_n,
            "yaml": None,
            "params": self.p.to_dict(),
            "status": "máximo de pasos alcanzado",
            "invariants_ok": (self.inv_violations == 0),
            "invariant_violations": self.inv_violations,
            "violation_details": list(self.violation_details),
            "fate_counts": counts,
            "fate_counts_stat": dict(f_counts) if f_counts else counts,
            "fate_pct_stat": dict(f_pct) if f_pct else {},
            "rule_defs": rule_defs,
            "membranes": membranes,
            "layout": layout,
            "links": [[a, b, t0] for (a, b), t0 in self.gui_links.items()],
            "scientific_series": res_curves or {},
            "validation_targets": targets,
            "frames": self.gui_frames,
        }

def run_replicates(params: SimulationParams, n_replicates: int = 10,
                   veh_pmlc2_ref: float | None = None, base_seed: int = 100) -> dict:
    """Ejecuta múltiples réplicas independientes y resume media, SD y curvas."""
    runs = [
        FastEntosisSimulator(params.with_overrides(seed=base_seed + r * 37), veh_pmlc2_ref=veh_pmlc2_ref).run()
        for r in range(n_replicates)
    ]

    ent_vals = np.array([x.entosis_pct_final for x in runs])
    failed_vals = np.array([x.n_failed_attempts for x in runs])
    curves_ent = np.vstack([x.entosis_pct_curve for x in runs])
    curves_pm = np.vstack([x.pmlc2_rel_curve for x in runs])
    curves_P = np.vstack([x.mean_P_curve for x in runs])
    curves_dM = np.vstack([x.mean_dM_curve for x in runs])
    pm_ref = float(np.mean([x.pmlc2_abs_curve[0] for x in runs]))
    fates_tot = {k: sum(x.fates_counts[k] for x in runs) for k in ("Death", "Release", "Division", "NoChange")}
    tot_f = sum(fates_tot.values())
    fates_pct = {k: (100.0 * v / tot_f if tot_f > 0 else 0.0) for k, v in fates_tot.items()}

    pmlc2_at = {h: float(np.mean([x.pmlc2_at_hours[h] for x in runs])) for h in (0.0, 2.0, 4.0, 6.0, 16.0)}
    pmlc2_at_sd = {
        h: float(np.std([x.pmlc2_at_hours[h] for x in runs], ddof=1)) if len(runs) > 1 else 0.0
        for h in (0.0, 2.0, 4.0, 6.0, 16.0)
    }

    return {
        "params": params.to_dict(),
        "n_replicates": n_replicates,
        "times_h": runs[0].times_h,
        "entosis_mean": float(ent_vals.mean()),
        "entosis_sd": float(ent_vals.std(ddof=1)) if n_replicates > 1 else 0.0,
        "entosis_reps": ent_vals,
        "entosis_curve_mean": curves_ent.mean(axis=0),
        "entosis_curve_sd": curves_ent.std(axis=0, ddof=1) if n_replicates > 1 else np.zeros_like(curves_ent[0]),
        "pmlc2_abs_t0": pm_ref,
        "pmlc2_rel_curve_mean": curves_pm.mean(axis=0),
        "pmlc2_rel_curve_sd": curves_pm.std(axis=0, ddof=1) if n_replicates > 1 else np.zeros_like(curves_pm[0]),
        "pmlc2_at_mean": pmlc2_at,
        "pmlc2_at_sd": pmlc2_at_sd,
        "mean_P_curve": curves_P.mean(axis=0),
        "mean_dM_curve": curves_dM.mean(axis=0),
        "fates_counts": fates_tot,
        "fates_pct": fates_pct,
        "total_events": tot_f,
        "failed_attempts_mean": float(failed_vals.mean()),
        "invariants_ok": all(x.invariants_ok for x in runs),
        "invariant_violations": sum(x.invariant_violations for x in runs),
    }
