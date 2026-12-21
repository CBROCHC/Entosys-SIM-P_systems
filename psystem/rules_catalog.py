"""rules_catalog.py - Catálogo formal ampliado de las 120 entradas (M0-M11), 10 observables (M12)
y 33 aristas causales (G01-G33) del simulador de entosis v2.

Nota: conserva las 120 entradas actuales del catálogo (10 adicionales respecto a la tabla base
de 110 entradas de la especificación inicial: +1 N1 y +9 N3 en módulos de extensión).

Desglose exacto:
  - N1 (núcleo necesario para D1-D4):  70 entradas
  - N2 (condición/respaldo experto):   22 entradas
  - N3 (mecanismo no confirmado):      28 entradas
  Total:                              120 entradas (119 reglas + 1 regla estructural/observación F04)
"""
from __future__ import annotations

from dataclasses import dataclass, field


@dataclass(frozen=True)
class RuleSpec:
    id: str
    module: str
    level: str            # "N1" | "N2" | "N3"
    compartment: str      # Env | Cell | Cx_P | Cx_D | Vac | Pair | Pop
    kind: str             # IPP | RP | STRUCT | VAR | PHANTOM
    lhs: str
    rhs: str
    param: str
    conserves: tuple[str, ...] = ()
    note: str = ""
    lhs_stoich: dict[str, int] = field(default_factory=dict)
    rhs_stoich: dict[str, int] = field(default_factory=dict)


def _r(rid, mod, lvl, comp, kind, lhs, rhs, param, cons=(), note="", ls=None, rs=None):
    return RuleSpec(rid, mod, lvl, comp, kind, lhs, rhs, param, tuple(cons), note, ls or {}, rs or {})


# Exactamente 120 entradas (70 N1, 22 N2, 28 N3)
RULES_CATALOG: list[RuleSpec] = [
    # ---- M0: Entorno y estímulos (18 entradas: 6 N1, 10 N2, 2 N3) ----
    _r("E01", "M0", "N1", "Env", "STRUCT", "t=0", "Narc_env^n", "dosis D1-D2", note="Inyección Narciclasina 0/0.1/0.5/1.0 uM"),
    _r("E02", "M0", "N1", "Env", "STRUCT", "t=0", "Y27632_env^y", "dosis D2", note="Inyección Y27632 0/1"),
    _r("E03", "M0", "N1", "Env", "IPP", "Narc_env", "∅", "k_clear", note="Decaimiento/consumo del fármaco (default 0 sin washout)"),
    _r("E04", "M0", "N1", "Env", "IPP", "Narc_env[p]", "Narc_i", "k_in_N", note="Entrada Narciclasina Env -> Cell"),
    _r("E05", "M0", "N1", "Env", "IPP", "Y27632_env[p]", "Y27632_i", "k_in_Y", note="Entrada Y27632 Env -> Cell"),
    _r("E06", "M0", "N2", "Cell", "IPP", "Narc_i", "∅", "k_out_N", note="Eflujo/inactivación de Narciclasina intracelular"),
    _r("E07", "M0", "N2", "Cell", "IPP", "Y27632_i", "∅", "k_out_Y", note="Eflujo/inactivación de Y27632 intracelular"),
    _r("E08", "M0", "N1", "Cell", "STRUCT", "t=0", "Cell(pools)", "X01", note="Heterogeneidad log-normal inicial (CV=0.25-0.35)"),
    _r("E09", "M0", "N2", "Env", "STRUCT", "t>=t_ECM", "ECM^+", "escenario", note="Matriz rígida / sustrato blando"),
    _r("E10", "M0", "N2", "Env", "STRUCT", "t>=t_hyp", "Hyp^+", "escenario", note="Hipoxia (activa RhoA/AMPK)"),
    _r("E11", "M0", "N2", "Env", "STRUCT", "t>=t_gluc", "Gluc_low^+", "escenario", note="Privación de glucosa"),
    _r("E12", "M0", "N2", "Env", "STRUCT", "t>=t_pH", "Acid^+", "escenario", note="Acidificación extracelular"),
    _r("E13", "M0", "N2", "Env", "STRUCT", "t>=t_ATP", "ATP_e^+", "escenario", note="ATP extracelular"),
    _r("E14", "M0", "N2", "Env", "STRUCT", "t>=t_ROS", "ROS_e^+", "escenario", note="Estrés oxidativo"),
    _r("E15", "M0", "N2", "Env", "STRUCT", "t>=t_TNF", "Inflam^+", "escenario", note="Señal inflamatoria"),
    _r("E16", "M0", "N2", "Env", "STRUCT", "t=0", "Lig^l", "escenario", note="Ligandos del suero (LPA/S1P)"),
    _r("E17", "M0", "N3", "Cell", "RP", "[Cell]_Env", "[Cell][Cell]_Env", "p_prolif", note="Proliferación de células libres (off si O01 es flujo)"),
    _r("E18", "M0", "N3", "Cell", "RP", "[Cell]_Env", "∅", "p_death0", note="Muerte basal de células libres (desacoplada de entosis)"),

    # ---- M1: Contactos célula-célula (11 entradas: 5 N1, 4 N2, 2 N3) ----
    _r("C01", "M1", "N1", "Pair", "RP", "[E0]_i, [E0]_j", "[E1,Ct]_i, [E1,Ct]_j", "p_c=1-exp(-κρ)", note="Contacto dinámico entre dos células libres"),
    _r("C02", "M1", "N1", "Pair", "RP", "[E1,Ct]_i, [E1,Ct]_j", "[E0]_i, [E0]_j", "p_b*(1-A/A_est)", note="Ruptura de contacto antes de polarizar/comprometerse"),
    _r("C03", "M1", "N1", "Cx_P", "IPP", "Ecad_f, Ct[p]", "Ecad_u", "k_cad_on", ("Ecad_tot",), "Unión E-cadherina en zona de contacto", {"Ecad_f": 1}, {"Ecad_u": 1}),
    _r("C04", "M1", "N1", "Cx_P", "IPP", "Ecad_u", "Ecad_f", "k_cad_off", ("Ecad_tot",), "Disociación de dímeros E-cadherina", {"Ecad_u": 1}, {"Ecad_f": 1}),
    _r("C05", "M1", "N1", "Cx_P", "IPP", "Ct[p]", "Ecad_f", "k_cad_rec", note="Reclutamiento lateral opcional si Ecad no conservada"),
    _r("C06", "M1", "N2", "Cx_P", "IPP", "Ecad_u, Ct[p]", "Ecad_u, Cat_a", "k_cat", note="Acople catenina/vinculina estabiliza unión"),
    _r("C07", "M1", "N3", "Cx_P", "IPP", "Ecad_u, Cat_a[p]", "Ecad_u, Cat_a, A_bar", "k_abar", note="Reclutamiento de anclaje cortical extra"),
    _r("C08", "M1", "N2", "Cell", "IPP", "Pcad_f, Ct[p]", "Pcad_u", "k_pcad", note="Aporte alternativo P-cadherina"),
    _r("C09", "M1", "N2", "Cx_P", "IPP", "Ecad_u", "Ecad_endo", "k_endo", note="Endocitosis de cadherina"),
    _r("C10", "M1", "N2", "Cx_P", "IPP", "Ecad_endo", "Ecad_f", "k_recyc", note="Reciclaje de cadherina a membrana"),
    _r("C11", "M1", "N3", "Pair", "RP", "[E1,Ct]_i, [E1,Ct]_j", "[E1,Ct,M_par]_i, [E1,Ct,M_par]_j", "p_par", note="Señal paracrina opcional entre vecinas"),

    # ---- M2: RhoA / ROCK / p190A / mDia1 (26 entradas: 14 N1, 4 N2, 8 N3) ----
    _r("R01", "M2", "N1", "Cx_P", "IPP", "RhoA_GDP, GEF[d]", "RhoA_GTP, GEF", "k_gef_P", ("RhoA_tot", "GEF_tot"), "Activación RhoA proximal por GEF", {"RhoA_GDP": 1}, {"RhoA_GTP": 1}),
    _r("R02", "M2", "N1", "Cx_D", "IPP", "RhoA_GDP, GEF[d]", "RhoA_GTP, GEF", "k_gef_D", ("RhoA_tot", "GEF_tot"), "Activación RhoA distal por GEF", {"RhoA_GDP": 1}, {"RhoA_GTP": 1}),
    _r("R03", "M2", "N1", "Cx_P", "IPP", "RhoA_GTP, GAP_a[d]", "RhoA_GDP, GAP_a", "k_gap_P", ("RhoA_tot", "p190A_tot"), "Inactivación RhoA proximal por p190A (R3)", {"RhoA_GTP": 1, "GAP_a": 1}, {"RhoA_GDP": 1, "GAP_a": 1}),
    _r("R04", "M2", "N1", "Cx_D", "IPP", "RhoA_GTP, GAP_a[d]", "RhoA_GDP, GAP_a", "k_gap_D", ("RhoA_tot", "p190A_tot"), "Inactivación RhoA distal por p190A", {"RhoA_GTP": 1, "GAP_a": 1}, {"RhoA_GDP": 1, "GAP_a": 1}),
    _r("R05", "M2", "N1", "Cx_P", "IPP", "RhoA_GTP", "RhoA_GDP", "k_hyd", ("RhoA_tot",), "Hidrólisis intrínseca GTP de RhoA", {"RhoA_GTP": 1}, {"RhoA_GDP": 1}),
    _r("R06", "M2", "N1", "Cx_D", "IPP", "RhoA_GTP", "RhoA_GDP", "k_hyd", ("RhoA_tot",), "Hidrólisis intrínseca GTP de RhoA distal", {"RhoA_GTP": 1}, {"RhoA_GDP": 1}),
    _r("R07", "M2", "N1", "Cx_P", "IPP", "RhoA_GTP, ROCK_i", "ROCK_a", "k_rk_on", ("RhoA_tot", "ROCK_tot"), "R1: activación ROCK1 por unión a RhoA-GTP", {"RhoA_GTP": 1, "ROCK_i": 1}, {"ROCK_a": 1}),
    _r("R08", "M2", "N1", "Cx_D", "IPP", "RhoA_GTP, ROCK_i", "ROCK_a", "k_rk_on", ("RhoA_tot", "ROCK_tot"), "R1 distal: activación ROCK1", {"RhoA_GTP": 1, "ROCK_i": 1}, {"ROCK_a": 1}),
    _r("R09", "M2", "N1", "Cx_P", "IPP", "ROCK_a", "RhoA_GTP, ROCK_i", "k_rk_off", ("RhoA_tot", "ROCK_tot"), "Disociación complejo RhoA-ROCK1", {"ROCK_a": 1}, {"RhoA_GTP": 1, "ROCK_i": 1}),
    _r("R10", "M2", "N1", "Cx_D", "IPP", "ROCK_a", "RhoA_GTP, ROCK_i", "k_rk_off", ("RhoA_tot", "ROCK_tot"), "Disociación complejo distal", {"ROCK_a": 1}, {"RhoA_GTP": 1, "ROCK_i": 1}),
    _r("R11", "M2", "N1", "Cx_P", "IPP", "RhoA_GTP, ROCK_i", "ROCK_a_Y", "k_rk_on*inh", ("RhoA_tot", "ROCK_tot"), "Atrapamiento alternativo o complejo inhibido", {"RhoA_GTP": 1, "ROCK_i": 1}, {"ROCK_a_Y": 1}),
    _r("R12", "M2", "N1", "Cx_P", "IPP", "ROCK_a, Y27632_i", "ROCK_a_Y", "k_y_on", ("ROCK_tot",), "Inhibición reversible de ROCK1 por Y27632", {"ROCK_a": 1}, {"ROCK_a_Y": 1}),
    _r("R13", "M2", "N1", "Cx_D", "IPP", "ROCK_a, Y27632_i", "ROCK_a_Y", "k_y_on", ("ROCK_tot",), "Inhibición reversible distal por Y27632", {"ROCK_a": 1}, {"ROCK_a_Y": 1}),
    _r("R14", "M2", "N1", "Cx_P", "IPP", "ROCK_a_Y", "ROCK_a, Y27632_i", "k_y_off", ("ROCK_tot",), "Disociación Y27632 (relevante para washout)", {"ROCK_a_Y": 1}, {"ROCK_a": 1}),
    _r("R15", "M2", "N2", "Cx_P", "IPP", "ECM[p], RhoA_GDP", "RhoA_GTP", "k_ecm_rho", ("RhoA_tot",), "Activación RhoA por rigidez matriz / hipoxia", {"RhoA_GDP": 1}, {"RhoA_GTP": 1}),
    _r("R16", "M2", "N2", "Cx_D", "IPP", "Gluc_low[p], RhoA_GDP", "RhoA_GTP", "k_met_rho", ("RhoA_tot",), "Activación RhoA por estrés metabólico", {"RhoA_GDP": 1}, {"RhoA_GTP": 1}),
    _r("R17", "M2", "N2", "Cx_P", "IPP", "Lig[p], RhoA_GDP", "RhoA_GTP", "k_lig_rho", ("RhoA_tot",), "Activación RhoA por LPA/S1P", {"RhoA_GDP": 1}, {"RhoA_GTP": 1}),
    _r("R18", "M2", "N3", "Cell", "IPP", "RhoA_GDP, mDia_i", "RhoA_GTP, mDia_a", "k_mdia", ("RhoA_tot",), "Rama mDia1/formina paralela", {"RhoA_GDP": 1, "mDia_i": 1}, {"RhoA_GTP": 1, "mDia_a": 1}),
    _r("R19", "M2", "N3", "Cell", "IPP", "mDia_a", "mDia_i", "k_mdia_off", (), "Desactivación mDia1"),
    _r("R20", "M2", "N2", "Cell", "IPP", "RhoA_GTP, GAP_i", "GAP_a", "k_p190_act", ("p190A_tot",), "Activación de p190A por Src/adhesión", {"GAP_i": 1}, {"GAP_a": 1}),
    _r("R21", "M2", "N3", "Cx_P", "IPP", "GAP_i, Ecad_u[p]", "GAP_a", "k_p190_cad", ("p190A_tot",), "Reclutamiento p190A por cadherina (Q3: ambos vs huésped)", {"GAP_i": 1}, {"GAP_a": 1}),
    _r("R22", "M2", "N3", "Cx_P", "IPP", "GAP_a", "GAP_i", "k_p190_off", ("p190A_tot",), "Desactivación p190A", {"GAP_a": 1}, {"GAP_i": 1}),
    _r("R23", "M2", "N3", "Cell", "IPP", "GEF_i, RhoA_GTP[p]", "GEF_a", "k_gef_fb", ("GEF_tot",), "Retroalimentación positiva RhoA->GEF", {"GEF_i": 1}, {"GEF_a": 1}),
    _r("R24", "M2", "N3", "Cell", "IPP", "GEF_a", "GEF_i", "k_gef_off", ("GEF_tot",), "Relajación GEF", {"GEF_a": 1}, {"GEF_i": 1}),
    _r("R25", "M2", "N3", "Cx_P", "IPP", "ROCK_a, GAP_a[p]", "ROCK_a_p190", "k_rk_p190", (), "Competencia opcional p190A/ROCK"),
    _r("R26", "M2", "N3", "Cell", "IPP", "ROCK_a, MYPT_a", "ROCK_a, MYPT_i", "k_mypt", (), "Inhibición MLCP (MYPT1) por ROCK1"),

    # ---- M3: Actomiosina y pMLC2 (10 entradas: 9 N1, 0 N2, 1 N3) ----
    _r("A01", "M3", "N1", "Cx_P", "IPP", "MLC2, ROCK_a[d]", "pMLC2, ROCK_a", "k_mlc_P", ("MLC2_tot",), "R2: fosforilación MLC2 proximal por ROCK1", {"MLC2": 1}, {"pMLC2": 1}),
    _r("A02", "M3", "N1", "Cx_D", "IPP", "MLC2, ROCK_a[d]", "pMLC2, ROCK_a", "k_mlc_D", ("MLC2_tot",), "R2 distal: fosforilación MLC2 por ROCK1", {"MLC2": 1}, {"pMLC2": 1}),
    _r("A03", "M3", "N1", "Cx_P", "IPP", "pMLC2, MLCP[p]", "MLC2, MLCP", "k_mlcp", ("MLC2_tot",), "Desfosforilación pMLC2 por MLCP (mantiene O04)", {"pMLC2": 1}, {"MLC2": 1}),
    _r("A04", "M3", "N1", "Cx_D", "IPP", "pMLC2, MLCP[p]", "MLC2, MLCP", "k_mlcp", ("MLC2_tot",), "Desfosforilación pMLC2 distal por MLCP", {"pMLC2": 1}, {"MLC2": 1}),
    _r("A05", "M3", "N1", "Cx_P", "IPP", "pMLC2, Actina_f", "Actomiosina", "k_am_on", ("MLC2_tot", "Actina_tot"), "R4: ensamblaje actomiosina proximal", {"pMLC2": 1, "Actina_f": 1}, {"Actomiosina": 1}),
    _r("A06", "M3", "N1", "Cx_D", "IPP", "pMLC2, Actina_f", "Actomiosina", "k_am_on", ("MLC2_tot", "Actina_tot"), "R4 distal: ensamblaje actomiosina distal", {"pMLC2": 1, "Actina_f": 1}, {"Actomiosina": 1}),
    _r("A07", "M3", "N1", "Cx_P", "IPP", "Actomiosina", "pMLC2, Actina_f", "k_am_off", ("MLC2_tot", "Actina_tot"), "Desensamblaje actomiosina proximal", {"Actomiosina": 1}, {"pMLC2": 1, "Actina_f": 1}),
    _r("A08", "M3", "N1", "Cx_D", "IPP", "Actomiosina", "pMLC2, Actina_f", "k_am_off", ("MLC2_tot", "Actina_tot"), "Desensamblaje actomiosina distal", {"Actomiosina": 1}, {"pMLC2": 1, "Actina_f": 1}),
    _r("A09", "M3", "N1", "Cell", "IPP", "X_CxP", "X_CxD", "k_diff", ("RhoA_tot", "MLC2_tot", "Actina_tot"), "Intercambio difusivo entre dominios Cx_P y Cx_D", {"RhoA_GDP": 1, "MLC2": 1, "Actina_f": 1}, {"RhoA_GDP": 1, "MLC2": 1, "Actina_f": 1}),
    _r("A10", "M3", "N3", "Cx_D", "IPP", "pMLC2, Actina_f, mDia_a[p]", "Actomiosina", "k_am_mdia", ("MLC2_tot", "Actina_tot"), "Refuerzo ensamblaje por mDia1", {"pMLC2": 1, "Actina_f": 1}, {"Actomiosina": 1}),

    # ---- M4: Polarización mecánica (4 entradas: 3 N1, 0 N2, 1 N3) ----
    _r("P01", "M4", "N1", "Cell", "RP", "[E1], Ecad_u>=theta_A", "[E2], Pol", "τ_pol", note="Transición contacto E1->E2 tras adhesión sostenida"),
    _r("P02", "M4", "N1", "Cx_P", "IPP", "Ecad_u[p], Actomiosina", "pMLC2, Actina_f", "k_relax_P", ("MLC2_tot", "Actina_tot"), "R6: relajación proximal mediada por p190A/E-cadherina", {"Actomiosina": 1}, {"pMLC2": 1, "Actina_f": 1}),
    _r("P03", "M4", "N1", "Cx_D", "IPP", "Pol[p], Actomiosina_P", "Actomiosina_D", "k_pol_shift", ("MLC2_tot", "Actina_tot"), "Redistribución/sesgo hacia el polo distal", {"Actomiosina": 1}, {"Actomiosina": 1}),
    _r("P04", "M4", "N3", "Cell", "STRUCT", "P > theta_P", "charge=1 (o -1)", "theta_P", note="Sincronía de polarización con carga de membrana"),

    # ---- M5: Selección de rol IC vs HC (3 entradas: 2 N1, 0 N2, 1 N3) ----
    _r("Ro01", "M5", "N1", "Pair", "RP", "[E2]_i, [E2]_j, ΔM>theta_M", "[E3,IC]_i, [E3,HC]_j", "sigmoid((ΔM-θ)/w)", note="R5: asignación de rol IC (más contráctil) vs HC (deformable)"),
    _r("Ro02", "M5", "N1", "Pair", "RP", "[E3,IC]_i, [E3,HC]_j, ΔM<theta_ab", "[E2]_i, [E2]_j", "τ_abort", note="Aborto de rol antes de compromiso I03"),
    _r("Ro03", "M5", "N3", "Pair", "RP", "[E3,IC]_i, [E3,HC]_j", "[E2]_i, [E2]_j", "p_swap", note="Inversión reversible de rol previa al punto de no retorno"),

    # ---- M6: Internalización (6 entradas: 5 N1, 0 N2, 1 N3) ----
    _r("I01", "M6", "N1", "Pair", "IPP", "[IC,HC]", "Prog", "k_prog*min(T_D/m,A/u)*D_j", note="R7: avance de penetración (cuello de botella T_D, A y D_j)"),
    _r("I02", "M6", "N1", "Cell", "IPP", "Prog", "∅", "k_rev", note="Retroceso mecánico si cae la tensión o deformabilidad"),
    _r("I03", "M6", "N1", "Pair", "RP", "Prog>=N_c", "Com", "τ_commit", note="Compromiso irreversible (cancela Ro02)"),
    _r("I04", "M6", "N1", "Pair", "STRUCT", "Prog>=N_int, Com", "[Cell_in]_{Vac_{HC}}", "N_int", note="R8: cierre de vacuola y creación dinámica de Vac"),
    _r("I05", "M6", "N1", "Pair", "RP", "[E3], Prog=0 sostenido", "[E1]", "τ_E3", note="Expiración de intento fallido (alimento de O09)"),
    _r("I06", "M6", "N3", "Pair", "RP", "[E3], Prog>0", "Abort_obs", "p_fail_inj", note="Fallo tardío con posible daño de membrana"),

    # ---- M7: Vacuola entótica (9 entradas: 4 N1, 3 N2, 2 N3) ----
    _r("V01", "M7", "N1", "Vac", "RP", "[Cell_in]_Vac", "Mat", "τ_mat", note="Maduración temprana de vacuola entótica"),
    _r("V02", "M7", "N1", "Vac", "IPP", "Mat[p], Lys", "Hid", "k_hyd_vac", note="Fusión lisosomal / acidificación (R9)"),
    _r("V03", "M7", "N1", "Vac", "IPP", "Hid", "∅", "k_hid_deg", note="Degradación/recambio de enzimas hidrolíticas"),
    _r("V04", "M7", "N1", "Host", "IPP", "Lys_i", "Lys", "k_lys_rec", note="Provisión lisosomal del huésped"),
    _r("V05", "M7", "N2", "Vac", "IPP", "Mat[p], pH", "pH_low", "k_acid", note="Acidificación V-ATPasa"),
    _r("V06", "M7", "N2", "Vac", "IPP", "LC3_i, Mat[p]", "LC3_vac", "k_lap", note="LAP (LC3-associated phagocytosis)"),
    _r("V07", "M7", "N2", "Vac", "IPP", "LC3_vac, Lys", "Hid", "k_lap_fus", note="Aceleración fusión lisosomal por LC3"),
    _r("V08", "M7", "N3", "Vac", "STRUCT", "E4", "E4, Dec", "once_per_mem", note="Señal de decisión única en vacuola"),
    _r("V09", "M7", "N3", "Vac", "IPP", "Lys, Narc_i[p]", "Lys_mod", "κ_L", note="Posible modulación lisosomal por Narciclasina"),

    # ---- M8: Destinos de la célula interna (13 entradas: 10 N1, 1 N2, 2 N3) ----
    _r("F01", "M8", "N1", "Cell_in", "IPP", "Hid[p]", "Det", "h_m*q(Hid)", note="R9: acumulación de daño/muerte por hidrólisis"),
    _r("F02", "M8", "N1", "Cell_in", "RP", "Det>=N_det", "F_death", "p_death", note="Compromiso irreversible a muerte entótica"),
    _r("F03", "M8", "N1", "Cell_in", "RP", "[E4], not Com_D", "F_rel", "h_r*s(t)", note="Escape / liberación de la célula interna"),
    _r("F04", "M8", "N1", "Cell_in", "VAR", "F_death=F_rel=F_div=0", "O05=NoChange", "competing", note="No-change como residuo competitivo en t=24h"),
    _r("F05", "M8", "N1", "Cell_in", "IPP", "Com_D", "∅", "k_dis_cell", note="Disolución progresiva de objetos internos"),
    _r("F06", "M8", "N1", "Vac", "IPP", "F_death", "Res", "k_res", note="Generación de restos post-muerte"),
    _r("F07", "M8", "N1", "Cell_in", "RP", "F_div", "E_mit", "h_d", note="Inicio de mitosis intravacuolar"),
    _r("F08", "M8", "N1", "Cell_in", "STRUCT", "[Φ, Det^n]_Cell", "∂ -> Vac(Det^n)", "phi", note="Disolución Φ de célula interna vacía"),
    _r("F09", "M8", "N1", "Vac", "STRUCT", "[Φ, Det^n, Hid^k]_Vac", "∂ -> Host(Det^n,Hid^k)", "phi", note="Disolución Φ de vacuola vacía"),
    _r("F10", "M8", "N1", "Cell_in", "STRUCT", "F_rel", "Cell->Env, Li", "τ_ref", note="Salida efectiva de IC al medio + periodo refractario"),
    _r("F11", "M8", "N2", "Cell_in", "STRUCT", "E_mit", "[Cell_a, Cell_b]_Vac", "binomial 1/2", note="División intravacuolar con reparto binomial"),
    _r("F12", "M8", "N3", "Cell_in", "RP", "Det, estrés", "F_apop", "p_apop", note="Muerte apoptótica alternativa (opcional)"),
    _r("F13", "M8", "N3", "Cell_in", "RP", "F_death", "R_nutr", "k_nutr", note="Aprovechamiento de nutrientes por el huésped"),

    # ---- M9: Farmacología Narciclasina (10 entradas: 5 N1, 0 N2, 5 N3) ----
    _r("Ph01", "M9", "N1", "Cell", "IPP", "RhoA_GDP, Narc_i[p]", "RhoA_GTP", "k_n_rho", ("RhoA_tot",), "M-N1 (preferida): activación directa RhoA por Narc", {"RhoA_GDP": 1}, {"RhoA_GTP": 1}),
    _r("Ph02", "M9", "N3", "Cell", "IPP", "GEF_i, Narc_i[p]", "GEF_a", "k_n_gef", ("GEF_tot",), "M-N2 (alternativa): Narc activa GEF", {"GEF_i": 1}, {"GEF_a": 1}),
    _r("Ph03", "M9", "N3", "Cell", "IPP", "GAP_a, Narc_i[p]", "GAP_i", "k_n_gap", ("p190A_tot",), "M-N3 (alternativa): Narc inhibe p190A", {"GAP_a": 1}, {"GAP_i": 1}),
    _r("Ph04", "M9", "N1", "Cell", "IPP", "Narc_i", "∅", "k_n_deg", note="Metabolismo/desensibilización (clave en H-a/H-c)"),
    _r("Ph05", "M9", "N1", "Cx_P", "IPP", "pMLC2, Narc_i[p]", "pMLC2_fb", "k_hb_fb", note="H-b: agotamiento/retroalimentación adaptativa"),
    _r("Ph06", "M9", "N1", "Cell", "IPP", "MLCP_i, t", "MLCP_a", "k_hc_mlcp", note="H-c: adaptación retardada MLCP / fosfatasa"),
    _r("Ph07", "M9", "N1", "Cell", "IPP", "ROCK_a, Y27632_i[p]", "ROCK_a_Y", "k_y_narc", ("ROCK_tot",), "Epistasis Y27632 domina aguas abajo de Narc", {"ROCK_a": 1}, {"ROCK_a_Y": 1}),
    _r("Ph08", "M9", "N3", "Cell", "IPP", "Narc_i, GEF_a", "GEF_a_sat", "k_sat", note="Saturación opcional del objetivo"),
    _r("Ph09", "M9", "N3", "Cell", "IPP", "Narc_i, Ecad_u", "Ecad_u_mod", "k_n_cad", note="Efecto secundario hipotético en cadherina"),
    _r("Ph10", "M9", "N3", "Cell", "IPP", "Narc_i, ATP_c", "ADP_c", "k_n_tox", note="Citotoxicidad alta dosis (>1 uM)"),

    # ---- M10: Homeostasis y limpieza (6 entradas: 3 N1, 0 N2, 3 N3) ----
    _r("H01", "M10", "N1", "Cell", "IPP", "Res", "∅", "k_clr_res", note="Eliminación de residuos post-lisis"),
    _r("H02", "M10", "N1", "Cell", "STRUCT", "[Φ]_Cell", "∂", "phi", note="Limpieza de membranas vacías"),
    _r("H03", "M10", "N1", "Cell", "IPP", "Li", "∅", "1/τ_ref", note="Expiración periodo refractario post-escape"),
    _r("H04", "M10", "N3", "Cell", "IPP", "MLC2_deg", "MLC2", "k_syn_mlc", note="Recambio lento síntesis/degradación MLC2"),
    _r("H05", "M10", "N3", "Cell", "IPP", "RhoA_GDP", "RhoA_deg", "k_deg_rho", note="Recambio lento RhoA (off si se exige conservación estricta)"),
    _r("H06", "M10", "N3", "Cell", "IPP", "Ecad_f", "Ecad_deg", "k_deg_cad", note="Recambio lento cadherina"),

    # ---- M11: Control estocástico / ejecución (4 entradas: 4 N1, 0 N2, 0 N3) ----
    _r("X01", "M11", "N1", "Pop", "STRUCT", "t=0", "pools~LogNormal(μ,CV)", "CV", note="Variabilidad inicial célula a célula"),
    _r("X02", "M11", "N1", "Pop", "STRUCT", "t=0", "reglas filtradas por EPP", "EPP", note="Aplicación única de probabilidad poblacional al inicio"),
    _r("X03", "M11", "N1", "Pop", "STRUCT", "x ∈ ℝ+", "floor(x)+Bern(frac(x))", "dt", note="Redondeo estocástico para IPP fraccional"),
    _r("X04", "M11", "N1", "Pop", "STRUCT", "t=0", "fase ciclo ~ U[0,1]", "phase", note="Fase de ciclo celular inicial uniforme"),
]

# Verificar recuentos exactos al importar
_lvl_counts = {"N1": 0, "N2": 0, "N3": 0}
for _rs in RULES_CATALOG:
    _lvl_counts[_rs.level] += 1
assert len(RULES_CATALOG) == 120, f"Se esperaban 120 entradas, hay {len(RULES_CATALOG)}"
assert _lvl_counts == {"N1": 70, "N2": 22, "N3": 28}, f"Recuento inesperado: {_lvl_counts}"


# ---------------- M12: 10 Observables ----------------
OBSERVABLES = [
    {"id": "O01", "name": "Entosis (%)", "formula": "100 * N_events_entosis / N_free_initial", "datasets": "D1, D2", "role": "Calibración primaria (T1-T6)"},
    {"id": "O02", "name": "Tiempo hasta internalización", "formula": "distribución t(I04) - t(C01)", "datasets": "—", "role": "Predicción comprobable"},
    {"id": "O03", "name": "Polarización P / ΔM", "formula": "T_D - T_P y P_i - P_j", "datasets": "—", "role": "Mecanismo / puente Fig. 1"},
    {"id": "O04", "name": "pMLC2 relativo (%)", "formula": "100 * pMLC2_tot(t) / mean(pMLC2_tot_Veh)", "datasets": "D3", "role": "Calibración cinética (T7)"},
    {"id": "O05", "name": "Destinos IC en 24 h (%)", "formula": "Death / Release / Division / No change", "datasets": "D4", "role": "Calibración de destinos (T8-T9)"},
    {"id": "O06", "name": "Tasa de muerte (hazard)", "formula": "event_death / cell-hours en vacuola", "datasets": "D4", "role": "Verificación analítica (≈0.036-0.05/h)"},
    {"id": "O07", "name": "Duración IC en vacuola", "formula": "t(F08/F10) - t(I04)", "datasets": "—", "role": "Predicción comprobable"},
    {"id": "O08", "name": "Invariantes de conservación", "formula": "13 cheques por tick (conservación, no-negatividad, anidamiento)", "datasets": "—", "role": "Auditoría de motor (0 violaciones)"},
    {"id": "O09", "name": "Intentos fallidos", "formula": "conteo de I05 (expiración E3 sin Prog) / pares", "datasets": "—", "role": "Predicción bajo Y27632 parcial"},
    {"id": "O10", "name": "Epistasis / interacción", "formula": "Δ(Combo - Veh) vs Δ(Narc - Veh) + Δ(Y27632 - Veh)", "datasets": "D2", "role": "Firma epistática (T5-T6)"},
]


# ---------------- 33 aristas causales G01-G33 ----------------
CAUSAL_GRAPH = [
    ("G01", "Env.Narc_env", "Cell.Narc_i", "+"),
    ("G02", "Env.Y27632_env", "Cell.Y27632_i", "+"),
    ("G03", "Cell.Narc_i", "Cx_P/D.RhoA_GTP", "+ (Ph01)"),
    ("G04", "Cell.Narc_i", "Cell.GEF_a", "+ (Ph02 alt)"),
    ("G05", "Cell.Narc_i", "Cx_P/D.GAP_a", "- (Ph03 alt)"),
    ("G06", "Cell.GEF_a", "Cx_P/D.RhoA_GTP", "+"),
    ("G07", "Cx_P/D.GAP_a", "Cx_P/D.RhoA_GTP", "-"),
    ("G08", "Cx_P/D.RhoA_GTP", "Cx_P/D.ROCK_a", "+ (R1)"),
    ("G09", "Cell.Y27632_i", "Cx_P/D.ROCK_a", "- (epistasis)"),
    ("G10", "Cx_P/D.ROCK_a", "Cx_P/D.pMLC2", "+ (R2)"),
    ("G11", "Cx_P/D.MLCP", "Cx_P/D.pMLC2", "-"),
    ("G12", "Cx_P/D.pMLC2", "Cx_P/D.Actomiosina", "+ (R4)"),
    ("G13", "Cx_P/D.Actomiosina", "O04:pMLC2_tot", "+"),
    ("G14", "Cx_P/D.pMLC2", "O04:pMLC2_tot", "+"),
    ("G15", "Pair.Ct", "Cx_P.Ecad_u", "+ (C03)"),
    ("G16", "Cx_P.Ecad_u", "Cell.A", "+"),
    ("G17", "Cx_P.Ecad_u", "Cx_P.GAP_a", "+ (Q3)"),
    ("G18", "Cx_P.Ecad_u", "Cx_P.Actomiosina", "- (R6)"),
    ("G19", "Cx_P.Actomiosina", "Cell.T_P", "+"),
    ("G20", "Cx_D.Actomiosina", "Cell.T_D", "+"),
    ("G21", "Cell.T_D", "Cell.P", "+"),
    ("G22", "Cell.T_P", "Cell.P", "-"),
    ("G23", "Cell.T", "Cell.D", "-"),
    ("G24", "Cell.P", "Pair.ΔM", "+ (IC-HC)"),
    ("G25", "Pair.ΔM", "Pair.Ro01", "+ (R5)"),
    ("G26", "Cell.T_D", "Pair.Prog", "+ (I01)"),
    ("G27", "Cell.A", "Pair.Prog", "+ (I01)"),
    ("G28", "Host.D", "Pair.Prog", "+ (I01)"),
    ("G29", "Pair.Prog", "Vac.creation", "+ (I04)"),
    ("G30", "Vac.Mat", "Vac.Hid", "+ (V02)"),
    ("G31", "Vac.Hid", "Cell_in.Det", "+ (F01)"),
    ("G32", "Cell_in.Det", "O05:Death", "+ (F02)"),
    ("G33", "Cell_in.E4", "O05:Release", "+ (F03)"),
]


def catalog_summary() -> dict:
    by_mod = {}
    by_lvl = {"N1": 0, "N2": 0, "N3": 0}
    for r in RULES_CATALOG:
        by_mod.setdefault(r.module, {"N1": 0, "N2": 0, "N3": 0, "total": 0})
        by_mod[r.module][r.level] += 1
        by_mod[r.module]["total"] += 1
        by_lvl[r.level] += 1
    return {
        "total_entries": len(RULES_CATALOG),
        "by_level": by_lvl,
        "by_module": by_mod,
        "n_observables": len(OBSERVABLES),
        "n_causal_edges": len(CAUSAL_GRAPH),
    }
