# Entosys-SIM P-systems v3

Simulador computacional de **entosis** (internalización célula-en-célula) formulado como un **sistema P celular con vecindad tipo tejido**, calibrado e inspeccionado frente a los datos experimentales y el análisis mecanístico de `Report.docx` y la especificación *«Entosis como sistema P: análisis del report del experto y especificación del modelo»* (15 de diciembre de 2026).

Integra dos motores complementarios sobre una interfaz interactiva en **Streamlit** con un visor **D3.js** autocontenido (funciona sin conexión una vez exportado):

* **Motor rápido vectorizado (`psystem/fast_engine.py`):** ejecuta poblaciones estadísticamente significativas (p. ej., `N = 800`, 20 réplicas) para calibración, barridos de escenarios (`D1–D4`), comparación de hipótesis (`H-a/H-b/H-c`, `M-N1/M-N2/M-N3`, `Q2`, `Q3`) y exportación enriquecida de frames al visor D3.
* **Motor simbólico YAML (`psystem/engine.py` + `templates/entosis_n1.yaml`):** ejecuta el sistema P de forma explícita regla a regla mediante el transductor YAML, con auditoría causal paso a paso mediante `gui/explain.py`.

---

## 1. Fundamento científico y decisiones de diseño

### 1.1 Cadena causal de partida (Report.docx y Figuras 1–2)

El modelo parte de la secuencia biológica documentada por el experto en `Report.docx` (texto, 2 figuras, 15 objetos moleculares, 9 reglas iniciales `R1–R9` y 4 tablas de datos):

1. **Activación de RhoA:** estímulos como la pérdida de adhesión a la matriz extracelular (ECM), el estrés metabólico o determinados fármacos favorecen el paso del interruptor molecular **RhoA-GDP → RhoA-GTP**, regulado por **GEF** (activadores) y **GAP** (inactivadores).
2. **Eje contráctil (ROCK1–MLC2/MLCP):** RhoA-GTP activa la quinasa **ROCK1 → ROCK1\***, que incrementa **pMLC2** por doble vía: fosforilación directa de **MLC2** e inhibición de su fosfatasa (**MLCP → MLCPi**). Ese motivo de doble negativo (`ROCK1* ⊣ MLCP ⊣ pMLC2`) amplifica la respuesta de contractilidad frente a una cascada lineal.
3. **Rama paralela de actina (mDia1):** RhoA-GTP activa **mDia1 → mDia1\***, que polimeriza **G-actina → F-actina**. La convergencia **F-actina + pMLC2 → Actomiosina** eleva la tensión cortical (`T`).
4. **Ruptura de simetría por contacto:** dos células forman uniones mediadas por **E-cadherina y cateninas** (variable de adhesión `A`), donde se recluta el regulador negativo **p190A-RhoGAP**. La caída local de RhoA-GTP en el polo proximal polariza la actividad RhoA–ROCK1 y la actomiosina contráctil hacia el polo distal opuesto (**polarización `P`**).
5. **Diferencia mecánica y roles:** la célula con mayor contractilidad polarizada tiende a actuar como **célula interna (IC)** y la más deformable como **célula hospedadora (HC)** (Figura 1: *diferencia mecánica IC vs. HC*, formalizada como `ΔM`).
6. **Internalización y destino:** la contracción distal de IC junto con el mantenimiento/reorganización de las uniones impulsa su entrada progresiva. Al cerrarse, IC queda dentro de una **vacuola entótica** derivada de la membrana de HC, donde puede degradarse lisosomalmente, persistir viable, dividirse o escapar.

### 1.2 Seis hallazgos científicos que moldean la arquitectura

El análisis cuantitativo del informe técnico identifica seis restricciones críticas que justifican la programación actual:

1. **La narciclasina actúa en la entrada, no en el destino (`D4`).** El reparto de destinos entre vehículo (Veh, `n = 69` internas) y narciclasina (`n = 111` internas) no muestra diferencias detectables (test exacto de Fisher: liberación `p = 0,84`, división `p = 1,0`, muerte `p = 1,0`, sin cambio `p = 0,73`). Por ello se **desacoplan** el módulo de entrada (`M1–M6`, gobernado por RhoA–ROCK1) y el de maduración/destino (`M7–M8`). La hipótesis previa de `Proyecto.pdf` de que ROCK1 sesga el destino no es contrastable con estos datos (faltan destinos bajo inhibición parcial), así que queda codificada como parámetro apagado (`κ_L = 0`).
2. **«Sin cambio» no es un destino terminal, sino censura a las 24 h.** En vez de elegir el destino con una única ruleta al internalizar, `M8` modela **riesgos competitivos por tick** sobre una sola ficha `Dec`. Las células internas que a las 24 h aún no han resuelto `Dec` se contabilizan como `NoChange`.
3. **La caída de pMLC2 a las 16 h exige un mecanismo de retroceso.** En `D3`, pMLC2 alcanza `254,6 %` a las 6 h y vuelve a `118,1 %` a las 16 h (`p = 0,012` 6 h vs. 16 h). Como el reporte no especifica el lazo de retroceso, el simulador implementa tres hipótesis conmutables: **H-a** (decaimiento/aclaramiento del estímulo farmacológico), **H-b** (retroalimentación negativa lenta vía GAP/Fb) y **H-c** (declive inespecífico tardío reforzando la inactivación de ROCK1\*).
4. **Las 9 reglas iniciales `R1–R9` son unidireccionales y saturan.** Sin reglas inversas (`turnover`), `pMLC2` y `F-actina` quedan atrapadas y no existe estado basal estable ni cinética pico-y-caída. Se añaden `R10–R14` (`ROCK1*→ROCK1`, `MLCPi→MLCP`, `mDia1*→mDia1`, `F-actina→G-actina`, `Actomiosina→F-actina+pMLC2`).
5. **El entorno debe ser un compartimento activo (`M0`).** `Report.docx` omite densidad celular, protocolo de lavado/exposición de fármacos, tipo de cultivo y nutrientes. `Env` gestiona dosis externas (`Narc`, `Y27`), entrada/eflujo intracelular, ECM, glucosa/ATP y la densidad `ρ` que gobierna los contactos.
6. **Inconsistencias de reporte obligan a mantener explícitas las ambigüedades `A1–A8`.** Entre ellas destacan: `Combo` en `D2` implica al menos 1 evento en `930 + 685 + 580` (≥ 2.195 células) frente a 1.731 reportadas; el numerador de `% de entosis` no especifica si cuenta estructuras CIC, internas o implicadas (`O01–O03`); en `D3` la columna Veh promedia `96,7 %` (no `100 %`); `D2` menciona Y27632 «durante una hora» antes de 24 h de narciclasina sin aclarar si se lavó (`E03`); `D4` tiene `n` pequeño (14–47 internas por réplica) y sin tiempos de entrada/resolución; y no se indica la línea celular ni si el cultivo es adherente o en suspensión.

### 1.3 Cobertura de huecos de `Report.docx`

| Hueco en el informe inicial | Efecto si no se cubre | Solución implementada en la especificación/código |
| :--- | :--- | :--- |
| `mDia1*` usado en `R7–R8` pero ausente en la tabla | Objeto implícito | Se añade `mDia1*` explícitamente al alfabeto |
| Ausencia de reglas inversas salvo `R2` y `R6` | Saturación irreversible | Reglas `R10–R14` (inferencia marcada `[I]`) |
| `R9` secuestra `pMLC2` y `F-actina` sin devolverlos | `pMLC2` inaccesible para `MLCP` | Desensamblaje `R14` y lectura `pMLC2_tot = pMLC2 + Actomiosina` |
| `p190A` y cateninas omitidos en la tabla de objetos | No puede escribirse la polarización | Pool explícito en `M3` (`Ecad`, `Cat`, `EcadCat`, `Un`, `p190A`, `p190A_r`) |
| `A`, `T` y `P` definidos sin fórmula | No evaluables por el motor | Funciones derivadas de contadores (§3.3) |
| Sin módulo vacuolar ni mecanismos de destino | No reproduce `D4` | Módulos `M7–M8` calibrados con `D4` |
| Fármacos sin diana explícita | No puede modelarse `D1–D3` | Módulo `M9` con alternativas `M-N1/M-N2/M-N3` |
| Sin escala temporal ni cantidades iniciales | Sin `dt` ni `N0` | Tick `Δt = 10 min`, calentamiento `12 h`, conteos conservativos (§3.2 y §3.5) |

---

## 2. Datos experimentales de referencia (`data/`)

Todos los archivos de `data/` proceden de las 4 tablas de `Report.docx`. Los estadísticos de Welch y Fisher exacto están documentados en la especificación y en `validation_out/validation_report.json` (`n = 3` en `D1/D2/D4`; `n = 4` en `D3`).

### 2.1 `D1_narciclasine_dose.csv` — Dosis-respuesta de narciclasina (24 h)

| Condición | Dosis (µM) | R1 (%) | R2 (%) | R3 (%) | Media ± DE (%) | vs. Veh | Células analizadas |
| :--- | ---: | ---: | ---: | ---: | :---: | :---: | ---: |
| `Veh` | 0,0 | 1,21 | 3,01 | 1,06 | 1,76 ± 1,09 | ×1,0 | 2.252 |
| `0.1uM` | 0,1 | 6,91 | 10,65 | 7,81 | 8,46 ± 1,95 (`1,96` en JSON) | ×4,8 (`p = 0,013`) | 2.549 |
| `0.5uM` | 0,5 | 10,96 | 13,73 | 8,99 | 11,23 ± 2,38 | ×6,4 (`p = 0,010`) | 2.225 |
| `1uM` | 1,0 | 13,36 | 16,19 | 13,17 | 14,24 ± 1,69 | ×8,1 (`p = 0,0009`) | 1.912 |

Ajuste `Emax` de referencia en `validation_report.json`: `E0 = 1,83 %`, asíntota `Emax = 14,57 %` (incremento ≈ `12,7` pp), `EC50 = 0,103 µM`, `R² = 0,880`. Dado que `0,1 µM` ya induce ≈ `54 %` del efecto máximo, la `EC50` está poco restringida (faltarían dosis de `0,01–0,05 µM`).

### 2.2 `D2_y27632_epistasis.csv` — Epistasis Y-27632 + narciclasina 1 µM (24 h)

| Condición | Narc (µM) | Y27632 | R1 (%) | R2 (%) | R3 (%) | Media ± DE (%) | Comparación clave | Células |
| :--- | ---: | ---: | ---: | ---: | ---: | :---: | :--- | ---: |
| `Veh` | 0,0 | 0 | 2,19 | 0,80 | 1,68 | 1,56 ± 0,70 | Referencia basal | 2.035 |
| `Y27632` | 0,0 | 1 | 0,30 | 0,18 | 0,00 | 0,16 ± 0,15 | −89,84 % vs. Veh (`p = 0,069`) | 1.391 |
| `Narciclasine` | 1,0 | 0 | 11,58 | 10,09 | 14,89 | 12,19 ± 2,46 | ×7,8 vs. Veh (`p = 0,012`) | 1.284 |
| `Combo` | 1,0 | 1 | 0,11 | 0,15 | 0,17 | 0,14 ± 0,03 | −98,83 % vs. Narc (`p = 0,0136`); vs. Y27632 `p = 0,87` | 1.731 |

Interacción epistática calculada en `validation_report.json`: **`−10,65` pp**. `Combo ≈ Y27632` demuestra que ROCK1 está funcionalmente aguas abajo tanto del tono basal como del estímulo de narciclasina.

### 2.3 `D3_pmlc2_kinetics.csv` — Cinética de pMLC2 con narciclasina 1 µM (% relativo)

| Tiempo | R1 | R2 | R3 | R4 | Media ± DE (%) | CV (%) | p vs. Veh |
| :--- | ---: | ---: | ---: | ---: | :---: | ---: | :---: |
| `Veh (0 h)` | 91,8 | 86,5 | 113,0 | 95,5 | 96,73 ± 11,48 | 12 | — |
| `2 h` | 196,4 | 234,8 | 133,4 | 144,2 | 177,18 ± 47,23 | 27 | 0,039 |
| `4 h` | 253,4 | 174,1 | 236,7 | 190,3 | 213,64 ± 37,49 | 18 | 0,006 |
| `6 h` | 274,4 | 268,0 | 296,5 | 179,4 | 254,56 ± 51,58 | 20 | 0,007 |
| `16 h` | 179,0 | 153,9 | 63,0 | 76,5 | 118,07 ± 57,04 | 48 | 0,51 |

Al comparar `D1` (entosis ×8,1) y `D3` (pMLC2 ×2,6 en el pico, ≈ ×1,9 de media temporal), el modelo infiere una **respuesta supralineal** con exponente efectivo **`n ≈ 2–3`**, coherente con un umbral gobernado por una *diferencia* mecánica entre dos células. Con `n ≈ 2–3`, un `−99 %` en entosis corresponde a una actividad ROCK1 residual de `13–23 %`, y un `−90 %` basal a `35–46 %`.

### 2.4 `D4_inner_cell_fates.csv` — Destino de células internas a 24 h

Los conteos enteros reconstruidos (`*_cnt_rec`) reproducen exactamente los porcentajes por réplica:

| Grupo | `n` internas | Muerte (%) | Liberación (%) | División (%) | Sin cambio (%) |
| :--- | ---: | :---: | :---: | :---: | :---: |
| `Veh` (3 réplicas) | 69 | 38 (55,1 %) | 11 (15,9 %) | 1 (1,4 %) | 19 (27,5 %) |
| `Narciclasine` (3 réplicas) | 111 | 61 (55,0 %) | 20 (18,0 %) | 2 (1,8 %) | 28 (25,2 %) |
| **Agrupado (IC95)** | **180** | **99 — 55,0 % (47,7–62,1)** | **31 — 17,2 % (12,4–23,4)** | **3 — 1,7 % (0,6–4,8)** | **47 — 26,1 % (20,2–33,0)** |

Los objetivos **`T1–T10`** quedan formalizados en `data/calibration_targets.json` (`T1–T6`: `% entosis`; `T7`: cinética pMLC2 en 0/2/4/6/16 h; `T8`: reparto agrupado D4; `T9`: invariancia de destinos Veh vs. Narc; `T10`: orden causal donde pMLC2 sube antes que la entosis y Y27632 bloquea la entrada).

---

## 3. Evolución desde alfa 3 y formalismo del sistema P

### 3.1 Qué cambia respecto a la versión alfa 3

| Aspecto | Versión alfa 3 (archivos en raíz) | Versión v2 / v3 |
| :--- | :--- | :--- |
| **Vacuola (`Vac`)** | Preexistente en cada célula desde el YAML | Se **crea dinámicamente** dentro de HC al completar `engulf` (`I04`) y se disuelve al morir/liberar a IC (`F09`, `F10`) |
| **Huésped elegible** | Célula libre con vacuola vacía | Célula libre sin `Vac` ni rol (`Inner`/`Host`/`Hv`) |
| **Disparo de `engulf`** | Regla única consumiendo promotores del medio | Cadena causal `contacto → polarización → roles → Prog ≥ N_int`, con actomiosina y uniones como catalizadores distribuidos |
| **Roles IC / HC** | Selección aleatoria | Dinámicos y simétricos en origen; decididos por `ΔM = P_i − P_j` |
| **Estocasticidad** | Solo orden de consumo | `IPP` (fracción por tick con redondeo estocástico) para cinética molecular y `RP` (probabilidad por tick) para eventos discretos |
| **Muerte de IC** | Disolución en un paso (riesgo de célula «escapada pero dentro») | Secuencia en tres pasos: digestión (`F07`) → disolución por regla `Φ` de IC (`F08`) → disolución de `Vac` (`F09`) |
| **Polaridad vs. polarización** | Carga de membrana (`+`, `−`, `0`) | Polarización mecánica `P = T_D − T_P` entre submembranas corticales `Cx_P` y `Cx_D` (la carga `P04` queda opcional en `N3`) |
| **Motor y UI** | Solo motor simbólico Python | Arquitectura dual: motor vectorizado (`fast_engine.py`) + simbólico YAML (`engine.py`), visor D3 enriquecido y pestaña de validación `D1–D4` |

### 3.2 Jerarquía de membranas y alfabeto de objetos

El sistema sigue una jerarquía celular con **canales de contacto simétricos** (tipo tisular) entre células libres hermanas:

```text
Env (piel / medio activo: Narc, Y27, ECM, Glc, Lig, densidad ρ)
 └── Cell_i (N células idénticas en t = -12 h)
      ├── Citosol: RhoA-GDP (reservorio), ECMa, ATP/ADP, Str, Lys, Mat, Cyc, Det,
      │            fichas de estado (E0–E4), Pol, Inner/Host, Hv, Prog, Dec, Narc_i, Y27_i
      ├── Cx_P (córtex proximal al contacto activo: cascada M1–M2 + Ecad/Cat/EcadCat/Un + p190A/p190A_r + Ct)
      ├── Cx_D (córtex distal opuesto al contacto: cascada M1–M2)
      └── Vac (0 o 1; nace solo en I04 cuando Cell_i se convierte en huésped: Ac, Lys_v, Hid)
           └── Cell_j (célula interna anidada; conserva su propia estructura Cell)
```

* Cada célula mantiene como máximo **un contacto activo** en v3 (que define qué dominio es `Cx_P`). Los contactos múltiples quedan como extensión `N3`.
* Los conteos iniciales (`N0`) de la especificación fijan órdenes de magnitud adimensionales (p. ej., `RhoA-GDP = 45`, `RhoA-GTP = 5`, `GEF = 10`, `GAP = 10`, `ROCK1 = 20`, `MLC2 = 60`, `MLCP = 15`, `G-actina = 80`, `mDia1 = 10`, `Ecad = 30`, `Cat = 30`, `p190A = 10` por dominio; reservorio citosólico `RhoA-GDP = 40`, `Lys = 12`, `Mat = 40`, `ATP = 100`).

### 3.3 Variables derivadas y lectura de `pMLC2`

En lugar de mantener objetos redundantes que puedan desincronizarse, las variables puente del reporte se evalúan como funciones de los contadores (*gating* condicional):

* **Adhesión (`A`):** `A = #Un` en `Cx_P` (las uniones se crean en pareja, por lo que `A` coincide en ambas células en contacto).
* **Tensión cortical (`T`):** `T = T_P + T_D`, donde `T_P = #Actomiosina(Cx_P)` y `T_D = #Actomiosina(Cx_D)`.
* **Polarización (`P`):** `P = T_D − T_P`, con versión normalizada `p = (T_D − T_P) / (T_D + T_P + 1) ∈ [−1, 1]`.
* **Diferencia mecánica (`ΔM`):** `ΔM(i, j) = P_i − P_j` para un par `(i, j)` en contacto.
* **Deformabilidad (`D`):** `D = max(0, 1 − T / T_ref)`.
* **Progreso de internalización (`I`):** `I = Prog / N_int ∈ [0, 1]`.
* **Observable `pMLC2` relativo (`O04`):** `pMLC2_tot = (pMLC2 + Actomiosina)` sumado sobre `Cx_P` y `Cx_D`, normalizado en porcentaje respecto a la media basal de vehículo (`veh_baseline_pmlc2` o `veh_pmlc2_ref`). Medir solo `pMLC2` libre subestimaría la señal real porque `R9` incorpora `pMLC2` en `Actomiosina`.

### 3.4 Invariantes de conservación verificados por tick (`O08`)

El motor comprueba las siguientes conservaciones estequiométricas y estructurales (salvo reglas de síntesis/degradación declaradas como `C11` o `R26` en `N3`):

* **RhoA:** `RhoA-GDP + RhoA-GTP` (en `Cx_P + Cx_D + reservorio`)
* **ROCK1:** `ROCK1 + ROCK1* + ROCK1-Y + ROCK1*-Y`
* **MLC2:** `MLC2 + pMLC2 + Actomiosina`
* **MLCP:** `MLCP + MLCPi`
* **Actina:** `G-actina + F-actina + Actomiosina`
* **mDia1:** `mDia1 + mDia1*`
* **E-cadherina:** `Ecad + EcadCat + Un` · **Catenina:** `Cat + EcadCat + Un`
* **p190A:** `p190A + p190A_r` · **GAP (en H-b):** `GAP + GAP-i`
* **Energía:** `ATP + ADP`
* **Fármaco:** `Narc(Env) + Σ Narc_i` (monótonamente no creciente salvo decaimiento `E04`)
* **Células:** `libres + internas vivas + huéspedes + muertas = N inicial`

### 3.5 Semántica temporal y convenciones estocásticas

* **Escala temporal:** `Δt = 10 min` por tick (`24 h = 144 ticks`, `6 h = 36 ticks`, `16 h = 96 ticks`).
* **Calentamiento:** `12 h` (`72 ticks`) sin fármacos ni contactos antes de `t = 0` para estabilizar el equilibrio basal de `pMLC2` y la maquinaria contráctil.
* **Y-27632 y Narciclasina:** el ensayo modela la adición de narciclasina en `t = 0` y el pretratamiento con Y-27632 en `t = −1 h`.
* **IPP vs. RP y redondeo estocástico (`X03`):** `IPP` (fracción `≈ k·Δt` de moléculas elegibles) rige reacciones de muchas copias; cuando `p·n < 1`, se aplica parte entera + Bernoulli de la fracción para evitar bloqueos artificiales. `RP` rige eventos de una sola ficha (contacto, polarización, roles, destino), incluyendo `RP = f(estado)` (logística sobre `ΔM` en `Ro01`).
* **Catalizadores:** `[d]` distribuido (cada ejecución paralela requiere su propia copia de enzima sin consumirla, produciendo saturación natural como `min(GEF, Narc_i, RhoA-GDP)` en `Ph01`) y `[p]` agrupado (un recurso abundante sirve a múltiples aplicaciones).
* **Regla de membrana vacía (`Φ`):** `[Φ, Det^n] → ∂` garantiza la disolución ordenada de la célula interna y la vacuola tras la digestión.

---

## 4. Catálogo de reglas, grafo causal y observables

### 4.1 Módulos `M0–M11` y observables `M12` (`O01–O10`)

El documento de especificación de diseño recoge **110 entradas** (109 reglas + la ausencia intencional `F04` de persistencia): `69` de nivel **N1** (mínimo para reproducir `D1–D4`), `22` de nivel **N2** (enriquecimiento con apoyo del reporte) y `19` de nivel **N3** (extensiones desactivadas por defecto). En la implementación **v3**, `psystem/rules_catalog.py` —verificado por `tests_v3.py` (`test_catalog_integrity`)— registra **`120` entradas totales**, **`10` observables (`O01–O10`)** y **`33` aristas causales (`G01–G33`)**, manteniendo `check_catalog_integrity()["ok"] == True`.

| Módulo | Función principal en el sistema P | Reglas clave / mecanismos |
| :--- | :--- | :--- |
| **M0 Entorno** | Medio activo, dosificación, lavado, ECM y estrés metabólico | `E01–E02` dosificación; `E03` lavado (`Q2`); `E04` aclaramiento de Narc (**H-a**); `E05–E08` entrada/eflujo; `E09–E15` anclaje ECM y ATP/estrés; `E16–E18` suero/proliferación/muerte basal (`N3`) |
| **M1 RhoA–ROCK1–MLC2** | Interruptor molecular y doble negativo en `Cx_P`/`Cx_D` | `R1–R6` cascada de `Report.docx`; `R10–R11` turnover; `R15–R17` estímulos ECM/estrés/suero; `R18–R19` difusión; `R20–R23` retroalimentación negativa (**H-b**); `R24` declive tardío de ROCK1\* (**H-c**) |
| **M2 Actina y actomiosina** | Polimerización y ensamblaje contráctil | `R7–R9` de `Report.docx`; `R12–R14` recambio y desensamblaje; `R25` retroalimentación mecánica (`N3`); `R26` recambio proteico (`N3`) |
| **M3 Contacto y adhesión (`A`)** | Vecindad tipo tejido y ruptura de simetría | `C01–C02` `contact`/`uncontact`; `C03–C07` complejo E-cadherina/catenina y `Un`; `C08–C10` reclutamiento de `p190A_r` e inactivación local de `RhoA-GTP` en `Cx_P` (con opción `Q3` solo en huésped) |
| **M4 Polarización (`P`)** | Detección emergente de asimetría | `P01–P03` ficha `Pol` con histéresis (`τ_pol`); `P04` codificación por carga de membrana (`N3`) |
| **M5 Roles (IC / HC)** | Asignación dinámica según `ΔM` | `Ro01` logística `σ((ΔM − θ_M) / w)`; `Ro02` reversión antes de avanzar; `Ro03` desempate aleatorio (`N3`) |
| **M6 Internalización (`I`)** | Avance contráctil y nacimiento de `Vac` | `I01` progreso escalado por `min(T_D/m, A/u)` y `D_j`; `I02–I03` regresión y aborto; `I04` `engulf` atómico (crea `Vac` y mueve IC); `I05` desmontaje de `Un`; `I06` relajación HC (`N3`) |
| **M7 Vacuola y maduración** | Transporte huésped → lumen | `V01` `E3→E4`; `V02–V03` acidificación `Ac`; `V04–V05` reclutamiento lisosomal `Lys_v`; `V06–V07` hidrolasas `Hid`; `V08` ficha `Dec`; `V09` acoplamiento ROCK1→destino (`κ_L = 0`) |
| **M8 Destinos de IC** | Riesgos competitivos por `Dec` | `F01` muerte (`h_m`), `F02` liberación (`h_r`), `F03` división (`h_d` + `Cyc`), `F04` persistencia (`NoChange`); `F06–F09` permeabilización, digestión y disoluciones `Φ`; `F10` `exit`; `F11` `divide` binomial; `F12–F13` (`N3`) |
| **M9 Farmacología** | Intervenciones conmutables | `Ph01` **M-N1** (potenciación GEF); `Ph02` **M-N2** (inhibición GAP); `Ph03` **M-N3** (activación directa ROCK1); `Ph04–Ph09` unión reversible de Y27632 a `ROCK1`/`ROCK1*`; `Ph10` inhibición de traducción (`N3`, hipótesis H-c) |
| **M10 Huésped y limpieza** | Retorno a `E0` y red de seguridad | `H01` y `H05` periodos refractarios de HC e IC liberada; `H02` disolución `Φ` global; `H03` reciclado de `Det`; `H04/H06` (`N3`) |
| **M11 Población y variabilidad** | Heterogeneidad y precisión estocástica | `X01` variabilidad lognormal inicial (`cell_cv`); `X02` subpoblaciones EPP (`N3`); `X03` redondeo estocástico IPP; `X04` desfase inicial del ciclo `Cyc` |

**Observables (`O01–O10`):** `O01` `% entosis` (foto a 24 h); `O02` `% entosis` acumulado; `O03` `% células implicadas`; `O04` `pMLC2` relativo (`%`); `O05` reparto de destinos (`Death`, `Release`, `Division`, `NoChange`); `O06` tiempos de evento; `O07` distribuciones de `A`, `T`, `P` y `ΔM`; `O08` invariantes de conservación; `O09` intentos fallidos (`Ro02` + `I03`); `O10` estadísticas multi-réplica (20 × `N = 800`).

### 4.2 Grafo causal (`G01–G33`)

Las 33 aristas dirigidas documentadas abarcan: señalización `RhoA–ROCK1–MLC2/MLCP` (`G01–G07`), rama `mDia1–actina–T` (`G08–G11`), adhesión `E-cadherina`, reclutamiento `p190A` y polarización `P` (`G12–G15`), progreso/roles (`G16–G18`), creación y maduración de `Vac` con destinos competitivos (`G19–G21`), inductores fisiológicos y farmacológicos (`G22–G27`), independencia de destinos respecto a narciclasina (`G28`), caída tardía de pMLC2 sin lazo confirmado en el reporte (`G29`), supralinealidad contractilidad→entosis (`G30`), densidad→contacto (`G31`), estabilización de uniones por tensión (`G32`, signo a confirmar) y exclusión de anidamiento (`G33`).

---

## 5. Arquitectura del código y estructura de archivos (`Entosys-SIM-P_systems_v3/`)

```text
Entosys-SIM-P_systems_v3/
├── app.py                              # Interfaz gráfica Streamlit (9 pestañas, motor dual)
├── run_simulator.py                    # Punto de entrada CLI unificado (fast / symbolic)
├── validate_v2.py                      # Script de validación T1–T10 y generación de informes
├── tests_v2.py                         # Pruebas unitarias del núcleo v2
├── tests_v3.py                         # Pruebas de integración GUI v3, catálogo y HTML offline
├── entosis_n1.yaml                     # Especificación YAML simbólica N1
├── calibrated_params_candidate.json    # Conjunto de 36 parámetros calibrados candidatos
├── requirements.txt                    # numpy, pandas, scipy, matplotlib, PyYAML, streamlit
├── README.md                           # Documentación del proyecto
├── data/
│   ├── D1_narciclasine_dose.csv        # Dosis-respuesta Narc (0–1 µM, 24 h)
│   ├── D2_y27632_epistasis.csv         # Epistasis Y-27632 + Narc 1 µM
│   ├── D3_pmlc2_kinetics.csv           # Cinética pMLC2 (0, 2, 4, 6, 16 h)
│   ├── D4_inner_cell_fates.csv         # Destinos de IC con conteos reconstruidos
│   └── calibration_targets.json        # Objetivos formales T1–T10
├── psystem/                            # Núcleo del simulador (desacoplado de la GUI)
│   ├── __init__.py                     # Exportaciones públicas (Simulator, parse_text, read_params)
│   ├── model.py                        # Estructuras de datos del P-sistema simbólico
│   ├── refs.py                         # Resolución de referencias relativas (self, partner, etc.)
│   ├── transducer.py                   # Compilación YAML → objetos del modelo
│   ├── engine.py                       # Motor simbólico paso a paso (Simulator)
│   ├── fast_engine.py                  # Motor rápido vectorizado (FastEntosisSimulator, run_replicates)
│   ├── parameters.py                   # SimulationParams y presets (18 escenarios)
│   ├── derived.py                      # Cálculo de variables derivadas (A, T, P, ΔM, D, I)
│   ├── rules_catalog.py                # Catálogo formal de 120 entradas, O01–O10 y G01–G33
│   ├── coherence.py                    # Verificación de integridad estequiométrica del catálogo
│   └── data_loader.py                  # Carga y resumen de datasets D1–D4
├── gui/                                # Capa de visualización y auditoría (solo lee grabaciones)
│   ├── __init__.py                     # Exporta Recorder
│   ├── recorder.py                     # Graba cada tick del Simulator en un dict/JSON autocontenido
│   ├── analysis.py                     # Tablas (membranas, invariantes, reglas, catálogo) y grafos DOT
│   ├── explain.py                      # Auditoría paso a paso para el motor simbólico
│   ├── viewer.py                       # build_html(recording): empaqueta visor offline D3.js
│   └── assets/
│       ├── d3.min.js                   # D3 v7 embebido (sin dependencias externas)
│       ├── viewer.html                 # Plantilla HTML con marcadores /*__CSS__/D3/DATA/JS__*/
│       ├── viewer.css                  # Estilos del visor interactivo
│       └── viewer.js                   # Lógica de renderizado SVG, zoom, arrastre y mini-gráficas
├── templates/
│   └── entosis_n1.yaml                 # Copia idéntica de entosis_n1.yaml usada por la barra lateral
└── validation_out/
    ├── summary_conditions.csv          # Resumen cuantitativo de 12 condiciones simuladas
    └── validation_report.json          # Métricas D1–D4, RMSE D3, T10 e invariantes
```

### 5.1 Flujo de datos y separación de responsabilidades

* **Ruta rápida (`FastEntosisSimulator`):** ejecuta la población en arrays NumPy a lo largo de `n_warm` (`12 h`) + `n_assay` (`24 h`, 144 ticks). Si `record_gui=True`, captura instantáneas de hasta `gui_max_cells` células (incluyendo submembranas `*_Cx_P`, `*_Cx_D`, `Vacuole`, contactos activos `links`, series científicas `entosis_pct`, `pmlc2_rel`, `mean_P`, `mean_dM`, `mean_A`, `mean_T`, conteo de destinos e invariantes) y devuelve un objeto `RunResult` con el diccionario `recording` listo para `gui/viewer.py`.
* **Ruta simbólica (`Simulator` + `Recorder`):** lee el texto YAML mediante `parse_text` / `load_system`, construye el árbol de membranas y ejecuta cada regla explícita. `Recorder` serializa todos los pasos al mismo esquema de grabación JSON consumido por las 9 pestañas de `app.py` y por `gui/explain.py` (en modo rápido, `explain.explain_at()` informa de forma controlada que la inspección regla a regla no está soportada en el motor vectorizado).
* **Visor offline (`gui/viewer.py`):** `build_html(recording)` serializa `recording` con `json.dumps(..., separators=(",", ":"))` (escapando `</` como `<\/`) y sustituye los cuatro marcadores `/*__CSS__*/`, `/*__D3__*/`, `/*__JS__*/` y `/*__DATA__*/` dentro de `gui/assets/viewer.html`, generando un HTML autónomo.

### 5.2 Escenarios (`presets`) disponibles

`run_simulator.py` y `app.py` exponen 18 presets desde `psystem/parameters.py`:
`baseline_veh`, `narc_0.1`, `narc_0.5`, `narc_1.0`, `y27632`, `combo`, `H-a`, `H-b`, `H-c`, `M-N1`, `M-N2`, `M-N3`, `Q3_host_only`, `Q2_washout_6h`, `full_n2_n3`, `partial_y27_narc`, `p190_kd` y `rock1_kd`.

### 5.3 Pestañas de la interfaz `app.py`

1. **Visor:** HTML D3.js embebido (reproducción `⏮ ◀ ▶ ▶| ⏭`, barra temporal, velocidad `0.5×–4×`, teclas `←/→/Espacio`, zoom/arrastre, coloreado por estado `E0–E4`, rol `IC/HC`, `pMLC2`, `ΔM`, total de objetos, profundidad, carga `P04` u objeto individual `Obj: ...`, exportación `SVG`/`PNG`).
2. **Membranas:** inspección por membrana y tablas de estado.
3. **Eventos:** registro temporal de contactos, internalizaciones y destinos.
4. **Resultados:** curvas científicas (`entosis_pct`, `pmlc2_rel`, `P`, `ΔM`, `A`, `T`).
5. **Validación D1–D4 (T1–T10):** muestra `validation_out/validation_report.json` de referencia y permite re-ejecutar una validación multi-réplica.
6. **Catálogo (120 reglas):** tabla interactiva del catálogo formal, observables `O01–O10` y aristas `G01–G33`.
7. **Mapa de reglas:** grafos DOT de dependencias de la grabación y del grafo causal `G01–G33`.
8. **Explicar:** evaluación paso a paso (disponible para el motor simbólico YAML).
9. **Grabación:** descarga de la grabación `.json` y del visor offline `.html`, más inspección de parámetros y YAML embebido.

---

## 6. Parámetros calibrados candidatos (`calibrated_params_candidate.json`)

| Grupo mecanístico | Parámetro | Valor | Papel en el modelo |
| :--- | :--- | ---: | :--- |
| **Fármacos y entrada** | `k_in_narc` | 1,3 | Ganancia de entrada/potenciación por narciclasina |
| | `k_narc` | 0,208 | Tasa de activación mediada por narciclasina |
| | `ec50_narc` | 0,105 | `EC50` aparente en µM (alineada con `D1`: `0,103 µM`) |
| | `y27_potency` | 0,75 | Potencia de inhibición de Y-27632 sobre ROCK1 |
| | `k_y_off` | 0,045 | Tasa de disociación reversible de Y-27632 |
| **Hipótesis caída `pMLC2`** | `t_ha_onset_h` / `k_ha_decay` | 6,0 h / 0,72 | Inicio y tasa de decaimiento para **H-a** |
| | `k_hb_fb` | 0,022 | Fuerza de retroalimentación negativa para **H-b** |
| | `k_hc_mlcp` / `t_hc_onset_h` / `t_hc_tau_h` | 1,75 / 6,2 h / 2,5 h | Refuerzo de fosfatasa/declive tardío para **H-c** |
| **Cascada `RhoA–ROCK1–MLC2`** | `k_gef_P` / `k_gef_D` | 0,024 / 0,036 | Activación por GEF en `Cx_P` y `Cx_D` |
| | `k_gap_P` / `k_gap_D` | 0,46 / 0,30 | Inactivación por GAP (mayor en `Cx_P` por `p190A`) |
| | `k_hyd_rho` | 0,045 | Hidrólisis basal de `RhoA-GTP` |
| | `k_rk_on` / `k_rk_off` | 0,065 / 0,14 | Activación / inactivación de `ROCK1` |
| | `k_mlc_P` / `k_mlc_D` | 0,056 / 0,078 | Fosforilación de `MLC2` en `Cx_P` y `Cx_D` |
| | `k_mlcp_base` | 0,105 | Desfosforilación basal por `MLCP` |
| | `k_am_on` / `k_am_off` | 0,09 / 0,08 | Ensamblaje / desensamblaje de `Actomiosina` |
| **Contacto, roles y entrada** | `kappa_c` | 0,05 | Tasa de formación de contactos (`C01`) |
| | `theta_M` / `w_M` | 3,8 / 1,6 | Umbral `ΔM` y anchura de la logística (`Ro01`) |
| | `p_role_max` | 0,04 | Probabilidad máxima por tick de asignación de rol |
| | `td_min_role` / `td_scale_role` | 6,8 / 6,2 | Escala/umbral de tensión distal para asignar rol |
| | `k_prog` / `N_int` | 1,56 / 26,0 | Velocidad y unidades necesarias de `Prog` para `engulf` |
| | `m_TD` / `u_A` | 11,8 / 18,0 | Costes/escala de contracción distal y adhesión (`I01`) |
| **Destinos (`D4`)** | `h_m_death` | 0,0112 | Riesgo de muerte lisosomal por tick |
| | `h_r_rel` | 0,004 | Riesgo de liberación por tick |
| | `h_d_div` | 0,0004 | Riesgo de división por tick |

**Nota de identificabilidad (§7.3–7.4 de la especificación):** los valores `h_m`, `h_r`, `h_d` coinciden con la estimación de riesgos competitivos asumiendo entrada distribuida en `2–16 h` (`h_m = 0,0117`, `h_r = 0,0037`, `h_d = 0,0004`) o sesgada hacia `8 h` (`0,0109`, `0,0034`, `0,0003`). Los datos actuales **no permiten identificar por separado**: (1) frecuencia de contacto vs. éxito por contacto, (2) tiempo de entrada vs. tasa de resolución en `D4`, (3) mecanismo real de la caída de `pMLC2` a 16 h, (4) diana molecular de narciclasina (`Ph01–Ph03`), ni (5) posible sesgo de ROCK1 sobre el destino.

---

## 7. Resultados de validación *in silico* (`validation_out/`)

Resultados de referencia guardados para **`N = 800` células × `20` réplicas** (`coherence_ok = true`, `all_invariants_ok = true`, `0` violaciones de conservación en las 12 condiciones):

### 7.1 Comparación de escenarios (`summary_conditions.csv`)

| Condición | Entosis media ± DE (%) | pMLC2 0 / 2 / 4 / 6 / 16 h (%) | Death / Release / Div / NC (%) | Invariantes |
| :--- | :---: | :---: | :---: | :---: |
| `baseline_veh` | 3,04 ± 0,63 | 100,0 / 101,2 / 99,4 / 96,5 / 87,7 | 39,9 / 14,0 / 1,4 / 44,7 | OK (0) |
| `narc_0.1` | 8,16 ± 0,85 | 100,0 / 144,7 / 188,0 / 205,6 / 107,3 | 52,5 / 16,8 / 1,7 / 29,0 | OK (0) |
| `narc_0.5` | 10,51 ± 0,99 | 100,0 / 173,7 / 227,5 / 244,4 / 115,5 | 55,0 / 17,7 / 2,0 / 25,4 | OK (0) |
| `narc_1.0` (**H-a**) | 11,00 ± 1,07 | 100,0 / 180,5 / 235,0 / 251,3 / 116,8 | 53,6 / 17,3 / 2,6 / 26,5 | OK (0) |
| `y27632` | 0,006 ± 0,028 | 100,0 / 65,8 / 47,0 / 36,5 / 27,1 | 100,0 / 0,0 / 0,0 / 0,0\* | OK (0) |
| `combo` | 0,019 ± 0,046 | 100,0 / 83,8 / 75,2 / 69,0 / 47,3 | 0,0 / 100,0 / 0,0 / 0,0\* | OK (0) |
| `H-b` | 12,79 ± 0,91 | 100,0 / 179,7 / 224,2 / 221,3 / 147,0 | 50,6 / 14,0 / 1,6 / 33,9 | OK (0) |
| `H-c` | 7,06 ± 0,78 | 100,0 / 180,5 / 235,0 / 251,3 / 123,1 | 53,3 / 17,2 / 1,0 / 28,5 | OK (0) |
| `M-N2` | 8,38 ± 0,91 | 100,0 / 150,2 / 190,1 / 204,5 / 106,5 | 54,7 / 16,6 / 1,5 / 27,1 | OK (0) |
| `M-N3` | 8,56 ± 1,06 | 100,0 / 139,3 / 198,3 / 234,6 / 108,8 | 54,7 / 15,3 / 1,0 / 29,0 | OK (0) |
| `Q2_washout_6h` | 10,19 ± 1,02 | 100,0 / 180,5 / 235,0 / 251,3 / 111,7 | 55,7 / 17,7 / 1,2 / 25,4 | OK (0) |
| `Q3_host_only` | 12,43 ± 1,13 | 100,0 / 180,6 / 236,7 / 256,0 / 121,2 | 55,3 / 16,0 / 1,8 / 26,9 | OK (0) |

*\* En `y27632` (`0,00625 %`) y `combo` (`0,01875 %`) sobre 16.000 células acumuladas (800 × 20) ocurren únicamente 1 y 3 eventos aislados respectivamente, por lo que su reparto de destinos es degenerado.*

### 7.2 Métricas clave frente a `T1–T10` (`validation_report.json`)

* **Curva dosis-respuesta `D1`:** ajuste simulado `E0 = 3,04 %`, `Emax = 11,50 %`, `EC50 = 0,065 µM`, `R² = 0,99998`. Captura la saturación monótona, aunque `baseline_veh` (`3,04 %`) queda ligeramente por encima de `D1` (`1,76 ± 1,09 %`) y `narc_1.0` (`11,00 %`) por debajo de `D1` (`14,24 ± 1,69 %`) y cerca del rango de `D2` (`12,19 ± 2,46 %`).
* **Epistasis `D2`:** `y27632` reduce la entosis `−99,79 %` vs. Veh (exp. `−89,84 %`) y `combo` la reduce `−99,83 %` vs. `narc_1.0` (exp. `−98,83 %`), reproduciendo la relación epistática fuerte.
* **Cinética `D3` (RMSE):** **`H-a` = `9,91`**, **`H-c` = `10,15`** y **`H-b` = `20,36`**. Tanto `H-a` como `H-c` reproducen bien el pico a 6 h y el retorno a 16 h; `H-b` mantiene una cola más alta (`147,0 %` a 16 h).
* **Destinos agrupados `D4` (`T8`):** los 4 porcentajes simulados agrupados caen **dentro del IC95 experimental**:
  * `Death`: `50,62 %` (`IC95 sim: 48,56–52,69 %`) ∈ `[47,7–62,1 %]` ✓
  * `Release`: `16,61 %` (`15,13–18,20 %`) ∈ `[12,4–23,4 %]` ✓
  * `Division`: `2,32 %` (`1,77–3,02 %`) ∈ `[0,6–4,8 %]` ✓
  * `NoChange`: `30,45 %` (`28,59–32,39 %`) ∈ `[20,2–33,0 %]` ✓
* **Discrepancia relevante en `T9` (Veh vs. Narc simulado):** con la potencia estadística de 20 réplicas × 800 células, la simulación sí muestra diferencias significativas en `Death` (`p = 1,20 × 10⁻⁷`: `39,9 %` Veh vs. `53,6 %` Narc) y `NoChange` (`p = 8,36 × 10⁻¹⁴`: `44,7 %` Veh vs. `26,5 %` Narc), mientras que `Release` (`p = 0,085`) y `Division` (`p = 0,174`) no difieren. Este desplazamiento (más censura `NoChange` en `baseline_veh`) conviene revisarlo frente a los tiempos reales de entrada cuando se disponga de *time-lapse*.
* **Orden causal `T10`:** aprobado (`t_pmlc2_150pct_h = 1,5 h`, `t_entosis_halfmax_h = 10,0 h`).

---

## 8. Instalación, ejecución y pruebas

### 8.1 Requisitos e instalación

Requiere **Python 3.10 o superior** (recomendación del repositorio base) y los paquetes de `requirements.txt`: `numpy>=1.24`, `pandas>=2.0`, `scipy>=1.10`, `matplotlib>=3.6`, `PyYAML>=6.0` y `streamlit>=1.32`.

Desde la carpeta `Entosys-SIM-P_systems_v3`:

```bash
python --version
python -m pip install -r requirements.txt
```

### 8.2 Interfaz interactiva (Streamlit + visor D3.js)

```bash
python -m streamlit run app.py
```

Abre la URL local mostrada en consola (`http://localhost:8501`). Selecciona el modo **Rápido vectorizado** (para presets `D1–D4`) o **Simbólico YAML** (para ejecutar `templates/entosis_n1.yaml` y usar la pestaña **8. Explicar**). Desde **9. Grabación** puedes exportar tanto el `.json` como el visor `.html` autocontenido.

*(Antes de arrancar `app.py` con el preset por defecto `narc_1.0`, revisa la incidencia #1 de la §9.)*

### 8.3 Ejecución por terminal (`run_simulator.py`)

El script CLI sí utiliza la clave real `pmlc2_abs_t0` y funciona en ambos modos:

```bash
# Modo rápido con preset, parámetros calibrados y exportación de grabación JSON para el visor
python run_simulator.py --mode fast --preset narc_1.0 --params-json calibrated_params_candidate.json --n-cells 800 --n-replicates 20 --export-recording demo.json --out resumen.json

# Comparar hipótesis de caída pMLC2 o mecanismo de narciclasina
python run_simulator.py --mode fast --preset H-b --params-json calibrated_params_candidate.json
python run_simulator.py --mode fast --preset M-N2 --params-json calibrated_params_candidate.json

# Modo simbólico explícito desde YAML
python run_simulator.py --mode symbolic --yaml entosis_n1.yaml --seed 42
```

---

## 9. Incidencias conocidas en el código actual (v3)

Verificadas directamente sobre el código fuente de `Entosys-SIM-P_systems_v3`:

1. **Desajuste `veh_pmlc2_ref` (bloquea `app.py` y `tests_v3.py` con `AttributeError`):** `FastEntosisSimulator.run()` devuelve un `RunResult` sin el atributo `.veh_pmlc2_ref` (el valor basal inicial está en `.pmlc2_abs_curve[0]`) y `run_replicates()` devuelve `"pmlc2_abs_t0"`, no `"veh_pmlc2_ref"`. Mientras no se exponga ese alias en `psystem/fast_engine.py`, hay que sustituir:
   * `app.py` línea 71: `.run().veh_pmlc2_ref` → `.run().pmlc2_abs_curve[0]`
   * `app.py` línea 94: `veh["veh_pmlc2_ref"]` → `veh["pmlc2_abs_t0"]`
   * `tests_v3.py` (`setUpClass`): `.run().veh_pmlc2_ref` → `.run().pmlc2_abs_curve[0]`
2. **Error de sintaxis aparente en `gui/assets/viewer.html` (línea 62):** la línea `const RECORDING = /*__DATA__*/;` es intencionadamente una plantilla. Al abrirse sin procesar, el parser interpreta `const RECORDING = ;`. Solo se debe abrir el HTML generado por `gui/viewer.py:build_html()`, o bien cambiar ambos archivos de forma conjunta (`/*__DATA__*/null` en la plantilla y `.replace("/*__DATA__*/null", data)` en `build_html`).
3. **Referencias ausentes en `Entosys-SIM-P_systems_v3/`:** el `README.md` original menciona `viewer_demo_narc1uM.html` (no incluido en el directorio) y falta `validation_out/validacion_T1_T9.png` (sí presente en `Entosys-SIM-P_systems_v2.zip` y como `input_file_0.png` en la raíz).
4. **Duplicación YAML:** `entosis_n1.yaml` y `templates/entosis_n1.yaml` son copias idénticas byte a byte; conviene sincronizarlas al editar reglas.
5. **Diferencia de conteo respecto al documento de diseño:** la especificación del 15/12/2026 documenta `110` entradas (109 reglas + `F04`), mientras que `psystem/rules_catalog.py` en v3 contiene `120` entradas (`test_catalog_integrity` comprueba `total_entries == 120`, `10` observables y `33` aristas).

---

## 10. Predicciones contrastables y preguntas abiertas (`Q1–Q14`)

### Predicciones falsables que aporta el simulador

* **Inhibición parcial de ROCK1** (dosis bajas de Y-27632): debería ralentizar la entrada e incrementar los intentos fallidos (`O09`: `Ro02`, `I03`) antes de reducir el porcentaje final de entosis.
* **Lavado de narciclasina a las 6 h (`Q2_washout_6h`):** permite discriminar **H-a** (caída rápida de `pMLC2` tras retirar el estímulo) frente a **H-c** (declive tardío intrínseco).
* **Silenciamiento de `p190A-RhoGAP`:** anula la ruptura de simetría (`P ≈ 0`, `ΔM ≈ 0`) y debería desplomar la entosis.
* **Dosis `0,01–0,05 µM` y `pMLC2` a `0,1/0,5 µM`:** permiten fijar con precisión `EC50` y el exponente supralineal `n`.

### Preguntas prioritarias al experto

* **Prioridad alta (bloquean la calibración):** `Q1` conteos crudos y definición exacta de `% de entosis` (foto vs. acumulado; CIC vs. IC vs. implicadas); `Q2` dosis real de Y-27632 y si se lavó tras 1 h; `Q3` si `p190A` se recluta en ambas células o solo en HC (como sugiere la Figura 2); `Q4` datos *time-lapse* (contactos/día, duración de entrada y tiempos de resolución por célula); `Q5` diana molecular de narciclasina y `pMLC2` a 8–12 h o tras lavado a las 6 h.
* **Prioridad media:** `Q6` línea celular, confluencia y adherencia/suspensión; `Q7` destinos con inhibición parcial de ROCK1; `Q8` si «salen» y «se escapan» son el mismo destino (`F02`); `Q9` impacto en la viabilidad/división/contractilidad de HC; `Q10` cinética y orden de acidificación y lisosomas; `Q11` medición separada de `pMLC2` o tensión en IC vs. HC.
* **Prioridad baja:** `Q12` requisitos para división intravacuolar; `Q13` datos con desprendimiento ECM o estrés metabólico; `Q14` curvas de `pMLC2` a `0,1` y `0,5 µM`.