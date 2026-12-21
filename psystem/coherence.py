"""coherence.py - Verificación automática de coherencia estequiométrica y estructural
del catálogo de 120 reglas (M0-M11) y sus 11 cantidades conservadas.
"""
from __future__ import annotations

from .rules_catalog import CAUSAL_GRAPH, OBSERVABLES, RULES_CATALOG, catalog_summary

# 11 cantidades conservadas en el núcleo cerrado (N1)
CONSERVED_POOLS = {
    "RhoA_tot": {"RhoA_GDP": 1, "RhoA_GTP": 1, "ROCK_a": 1, "ROCK_a_Y": 1},
    "ROCK_tot": {"ROCK_i": 1, "ROCK_a": 1, "ROCK_a_Y": 1},
    "MLC2_tot": {"MLC2": 1, "pMLC2": 1, "Actomiosina": 1},
    "Actina_tot": {"Actina_f": 1, "Actomiosina": 1},
    "Ecad_tot": {"Ecad_f": 1, "Ecad_u": 1, "Ecad_endo": 1},
    "p190A_tot": {"GAP_i": 1, "GAP_a": 1},
    "GEF_tot": {"GEF_i": 1, "GEF_a": 1},
    "mDia_tot": {"mDia_i": 1, "mDia_a": 1},
    "Cat_tot": {"Cat_a": 1},
    "MYPT_tot": {"MYPT_a": 1, "MYPT_i": 1},
    "Lys_tot": {"Lys": 1, "Hid": 1},
}


def check_stoichiometry() -> dict:
    """Comprueba balance estequiométrico exacto para todas las reglas que declaran lhs_stoich/rhs_stoich."""
    checked = []
    violations = []
    for r in RULES_CATALOG:
        if not r.lhs_stoich and not r.rhs_stoich:
            continue
        for pool_name in r.conserves:
            if pool_name not in CONSERVED_POOLS:
                continue
            weights = CONSERVED_POOLS[pool_name]
            lhs_sum = sum(weights.get(k, 0) * v for k, v in r.lhs_stoich.items())
            rhs_sum = sum(weights.get(k, 0) * v for k, v in r.rhs_stoich.items())
            entry = {"rule": r.id, "pool": pool_name, "lhs": lhs_sum, "rhs": rhs_sum, "ok": lhs_sum == rhs_sum}
            checked.append(entry)
            if lhs_sum != rhs_sum:
                violations.append(entry)
    return {
        "n_pools_defined": len(CONSERVED_POOLS),
        "n_checks": len(checked),
        "n_violations": len(violations),
        "violations": violations,
        "checks": checked,
    }


def check_catalog_integrity() -> dict:
    """Audita IDs únicos, recuentos N1/N2/N3, aristas causales y observables."""
    ids = [r.id for r in RULES_CATALOG]
    duplicates = [x for x in set(ids) if ids.count(x) > 1]
    n1_rules = [r for r in RULES_CATALOG if r.level == "N1"]
    summary = catalog_summary()
    stoich = check_stoichiometry()
    # Verificar que las 4 cadenas críticas N1 tienen todas sus reglas presentes
    required_chains = {
        "adhesion_contact": ["C01", "C02", "C03", "C04"],
        "signaling_rho_rock": ["R01", "R02", "R03", "R04", "R07", "R08", "R12", "R13", "R14"],
        "actomyosin_pmlc2": ["A01", "A02", "A03", "A04", "A05", "A06", "A07", "A08", "A09"],
        "polarization_role_int": ["P01", "P02", "P03", "Ro01", "Ro02", "I01", "I02", "I03", "I04", "I05"],
        "vacuole_fates": ["V01", "V02", "V03", "V04", "F01", "F02", "F03", "F04", "F05", "F06", "F07", "F08", "F09", "F10"],
        "pharma_cleanup": ["Ph01", "Ph04", "Ph05", "Ph06", "Ph07", "H01", "H02", "H03"],
    }
    id_set = set(ids)
    missing_chains = {k: [x for x in v if x not in id_set] for k, v in required_chains.items()}
    missing_chains = {k: v for k, v in missing_chains.items() if v}

    missing_stoich = [r.id for r in RULES_CATALOG if r.conserves and not (r.lhs_stoich or r.rhs_stoich)]
    return {
        "ok": (not duplicates) and (stoich["n_violations"] == 0) and (not missing_chains) and (not missing_stoich) and len(RULES_CATALOG) == 120,
        "missing_stoich": missing_stoich,
        "summary": summary,
        "duplicates": duplicates,
        "n1_count": len(n1_rules),
        "stoichiometry": stoich,
        "missing_chains": missing_chains,
        "observables": OBSERVABLES,
        "causal_edges": len(CAUSAL_GRAPH),
    }
