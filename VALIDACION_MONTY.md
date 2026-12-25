# Validación de `kmc3d` con MONTY, paso a paso

> **Qué es este documento.** Explica con detalle todo el trabajo de validación de `kmc3d`
> frente a MONTY (Boerrigter et al. 2004). Ese trabajo lo hizo Claude en las sesiones del
> 24 y 25 de noviembre de 2026, y está en los commits `48145f4` (parte A: metodología) y
> `f36c477` (parte B: las tres grasas). El documento se escribió el 2026-11-26 a partir de lo
> que hay en el repositorio: el código, los tests, `data/monty2004/`, el notebook
> `notebooks/03_validacion_monty.ipynb` con sus salidas guardadas, `PLAN_3DkMC.md` §11 y
> los artículos de `references/papers/`. Los números son los de esas salidas. Varios se
> volvieron a comprobar al escribirlo, y se indica cuáles. Los enlaces llevan a la línea
> del código.
>
> **Aviso.** En este trabajo, β-hematina solo aparece como **grafo de prueba**, con las
> energías provisionales de `presets.beta_hematin`. Nada de lo que sigue es un resultado
> sobre β-hematina.

## Índice

1. [Resumen](#1-resumen)
2. [Punto de partida: qué hace MONTY y por qué no bastaba `KMC3D`](#2-punto-de-partida-qué-hace-monty-y-por-qué-no-bastaba-kmc3d)
3. [Qué se sacó de cada artículo](#3-qué-se-sacó-de-cada-artículo)
4. [Decisiones tomadas](#4-decisiones-tomadas)
5. [El código nuevo](#5-el-código-nuevo)
6. [Los scripts](#6-los-scripts)
7. [Los datos: `data/monty2004/`](#7-los-datos-datamonty2004)
8. [Los tests](#8-los-tests)
9. [El notebook 03, sección por sección](#9-el-notebook-03-sección-por-sección)
10. [Catálogo de figuras, cachés y barridos](#10-catálogo-de-figuras-cachés-y-barridos)
11. [Resultados frente a los criterios de aceptación](#11-resultados-frente-a-los-criterios-de-aceptación)
12. [Lo que no cuadra y lo pendiente](#12-lo-que-no-cuadra-y-lo-pendiente)
13. [Cómo reproducirlo](#13-cómo-reproducirlo)
14. [Incoherencias encontradas al escribir este documento](#14-incoherencias-encontradas-al-escribir-este-documento)

---

## 1. Resumen

**Objetivo.** Comprobar que `kmc3d` reproduce las curvas de **fracción de adhesión**
S(Δμ) por cara que publicó MONTY para tres grasas: β-16.16.16 (Fig. 2 del artículo),
β′-10.12.10 (Fig. 3) y β′-16.16.14 (Fig. 4). Lo anterior del proyecto (`KMC3D`, sus
tasas, grafos, semillas y trayectorias congeladas) no se toca.

**Qué se construyó.**
- [`BasisGraph`](kmc3d/basis_graph.py#L108): un grafo cristalino con Z unidades de
  crecimiento (GU) por celda. Es el formato de MONTY, y el `CrystalGraph` del proyecto
  solo admite una.
- [`SlabKMC`](kmc3d/slab.py#L144): un motor kMC de **una superficie (hkl) periódica**
  (el modo *slab* de MONTY), con las tasas de MONTY,
  [`MontyRates`](kmc3d/slab.py#L71).
- [`kmc3d/monty.py`](kmc3d/monty.py): un punto de una curva S(Δμ)
  ([`sticking_point`](kmc3d/monty.py#L119)), los umbrales por cara, la referencia
  digitalizada y la comparación por grupos de caras.
- Tres scripts:
  - [`transcribir_grasas.py`](scripts/transcribir_grasas.py) transcribe los grafos de
    Hollander et al. 2003;
  - [`digitalizar_monty.py`](scripts/digitalizar_monty.py) digitaliza las Figs. 2–4;
  - [`run_monty.py`](scripts/run_monty.py) lanza los barridos, que se pueden reanudar.
- Los datos de [`data/monty2004/`](data/monty2004/README.md), 26 tests nuevos y el
  notebook 03.

**Qué salió.**
- Parte A (metodología, sin datos de grasas):
  - las tasas coinciden con las del proyecto en los 2187 códigos de vecindad;
  - S(Δμ = 0) → 0 como 1/N en la cara lisa y como 1/√N en las rugosas;
  - con las reglas de MONTY, crecer (hkl) a +Δμ y disolver (−h−k−l) a −Δμ dan la misma
    velocidad (simetría partícula-hueco);
  - Kossel se comporta como predice Hartman-Perdok;
  - la energía de borde exacta de Onsager queda entre las dos estimaciones de nucleación
    2D;
  - el slab coincide con el cristal finito de `KMC3D` cuando este es grande (98–99 % con
    L = 48);
  - describir el mismo cristal con una supercelda no cambia las curvas;
  - las caras opuestas de un cristal P-1 coinciden.
- Parte B (grasas):
  - los grafos transcritos reproducen la Tabla 3 de Hollander (redes conexas) dentro del
    3 %, salvo una errata del artículo;
  - los **19 grupos** de curvas quedan dentro de la tolerancia fijada (±20 % o
    ±1 kcal/mol), y en las tres grasas los grupos salen en el **mismo orden** que en MONTY;
  - en β-16.16.16, Δμ(S = ½) de los grupos 4–6 coincide con MONTY a 0.1 kcal/mol.

**Qué no cuadra** (§12): la basal (002) de β′-10.12.10 sale un 10 % baja (41.4 frente a
46.1 kcal/mol), y en β′-16.16.14 las caras (111), (112) y (113) van con (110), cuando
MONTY las dibuja con (1-14). Ninguna de las dos diferencias es ruido estadístico, y su
causa no está resuelta.

---

## 2. Punto de partida: qué hace MONTY y por qué no bastaba `KMC3D`

### 2.1 Qué hace MONTY

MONTY (S. X. M. Boerrigter, G. P. H. Josten, J. van de Streek, F. F. A. Hollander,
J. Los, H. M. Cuppen, P. Bennema y H. Meekes, *J. Phys. Chem. A* **108**, 5894–5902,
2004) es un Monte Carlo cinético de crecimiento cristalino sobre **cualquier estructura
cristalina y en cualquier orientación**.
- El cristal se describe con un **grafo cristalino**: qué GU se enlaza con cuál y con qué
  energía, obtenida de un campo de fuerzas.
- La fase madre (solución o fundido) se describe con sus magnitudes termodinámicas de
  volumen: energía, entropía y volumen.
- No simula un cristal finito sino **una cara (hkl)**, con contorno periódico en el plano
  de la cara. Para cada cara mide la **fracción de adhesión** S en función de la fuerza
  impulsora Δμ.
- La curva S(Δμ) tiene forma de S. Su arranque marca el Δμ a partir del cual la
  nucleación 2D deja de frenar a la cara, y por tanto lo estable que es.

### 2.2 Por qué `KMC3D` no bastaba

| | MONTY | `KMC3D` (lo que ya había) |
|---|---|---|
| Sistema | una superficie (hkl) periódica (*slab*) | un cristal finito que crece por todas sus caras |
| GU por celda | Z cualquiera (2 y 8 en las grasas) | una (red de Bravais, `CrystalGraph`) |
| Medida | S = (N_g − N_e)/N_g y R por cara | velocidades por cara en el cristal finito |
| Huecos cerrados | pueden llenarse (inclusiones) | no se llenan (decisión D4) |
| Energías | kcal/mol (CVFF), T explícita | kT |

Las dos primeras diferencias obligaban a escribir un grafo con base y un motor de
superficie nuevos. La regla de `CLAUDE.md` de no cambiar `engine.py`, `rates.py`,
`graph.py` ni `seeds.py` (sus trayectorias están congeladas con hashes en
`tests/test_diffusion.py::TestNoDiffusionUnchanged`) llevó a hacerlos **módulos
aparte**: `basis_graph.py`, `slab.py` y `monty.py`. Ninguno modifica nada de lo anterior.

---

## 3. Qué se sacó de cada artículo

Los artículos están en `references/papers/`. Cada uno tiene un `result.md` (OCR) y las
figuras en `images/`.

### 3.1 Boerrigter et al. 2004: el artículo de MONTY

`references/papers/MONTY2004/`. Resumen de lo que se tomó de cada parte y de dónde
quedó:

| Parte del artículo | Qué dice | Dónde quedó en `kmc3d` |
|---|---|---|
| §2.1, ecs. 1–13 | probabilidades de unión y despegue con λ1 y λ2 | [`MontyRates`](kmc3d/slab.py#L71) |
| §2.2, ecs. 14–16 | *n-fold way* (BKL) y paso de tiempo | [`SlabKMC.step`](kmc3d/slab.py#L511), `time_mode` |
| §2.3 | condición STS (*solid-to-solid*) | `allow_enclosed=True` y la regla de despegue |
| §2.4 | celda de capa, formato `.cfg`, tabla de consulta binaria | [`slice_cell`](kmc3d/basis_graph.py#L532), código de bits |
| §2.5, ecs. 17–19 | Δμ y condiciones experimentales | Δμ en kT o kcal/mol ([`delta_mu_kT`](kmc3d/monty.py#L112)) |
| §2.6, ecs. 20–22 | velocidad R y fracción de adhesión S | [`growth_rate`](kmc3d/slab.py#L636), [`sticking_fraction`](kmc3d/slab.py#L627) |
| §3.1 | protocolos de simulación de las grasas | [`MONTY_PROTOCOLS`](kmc3d/monty.py#L45) |
| Fig. 1 | morfologías de energía de unión (Cerius²) | notebook 03, §3.2 |
| Figs. 2–4 y §3.2 | curvas S(Δμ) por cara, grupos, umbrales y cocientes | `data/monty2004/referencia_figuras.csv` |
| Apéndice B | relación entre R y S | (solo como contexto) |

#### 3.1.1 Tasas (§2.1)

MONTY parte de la diferencia de energía libre de Gibbs de un evento en el sitio i
(ec. 5): ΔG_i = ΔU_i − TΔS + PΔV. La entropía de la GU es la misma en cualquier sitio de
la superficie y solo cuenta la diferencia entre fases, ΔS = S^mol − S^cryst (ec. 6).
- **Interacción con la fase madre (ec. 8).** Una GU que se une pierde una fracción de su
  interacción con la fase madre proporcional a la energía que gana en el cristal:
  U_i^moth,eff = (U_i / U^cryst)·U^moth.
- **Energía de un evento (ec. 9).** ΔU_i = (U^moth/U^cryst − 1)·U_i.
- **Balance detallado (ec. 10).** P^growth/P^etch = exp(ΔG/kT).
- **Probabilidades (ecs. 11 y 12).** Con β = 1/kT y ΔU = U^moth − U^cryst:

```
P_growth = exp[ −β λ1 (ΔU − ΔU_i) − β (λ2 − 1) Δμ ]
P_etch   = exp[ −β (λ1 − 1)(ΔU − ΔU_i) − β λ2 Δμ ]
Δμ = ΔU − TΔS + PΔV                         (ec. 13; en el OCR sale como «12» repetida)
```

**Cómo se pasó a `kmc3d`.** En `kmc3d` las energías de enlace son positivas: E (la del
sitio) = −U_i y E_cr = −U^cryst. U^cryst es la energía de red por GU, es decir, la de una
GU en posición de kink: la mitad de sus enlaces, E_cr = Σφ/Z
([`BasisGraph.lattice_energy`](kmc3d/basis_graph.py#L176)).
- Con U^moth = 0 (lo que usó MONTY en las grasas), ΔU − ΔU_i = U_i − U^cryst = E_cr − E.
- Con x = E − E_cr (x = 0 en el kink), y en unidades de kT:

```
k+ = k0 · exp[ (1 − λ2)·Δμ + λ1·x ]
k− = k0 · exp[ −λ2·Δμ − (1 − λ1)·x ]          k+/k− = exp(Δμ + x)  (no depende de λ)
```

Es exactamente la familia `SplitRates(a_mu, b_E)` que el proyecto ya tenía
(`k+ = k0·exp[a_mu·Δμ + b_E·x]`), con **a_mu = 1 − λ2 y b_E = λ1**. El propio artículo lo
confirma:
- con λ1 = 0, la unión no depende del sitio;
- con λ1 = 1, el despegue no depende del sitio;
- λ1 = λ2 = 0 es la «lluvia aleatoria» de Gilmer y Bennema;
- λ1 = λ2 = ½ es el «muestreo eficiente» que MONTY usó en todas las grasas, y equivale a
  `SplitRates.symmetric`.

Por eso [`MontyRates`](kmc3d/slab.py#L71) guarda `a_mu` y `b_E`
([`__init__`](kmc3d/slab.py#L90)) y calcula las tasas con la misma expresión
([`attach`](kmc3d/slab.py#L123), [`detach`](kmc3d/slab.py#L127)), para dar las mismas
tasas bit a bit. [`from_split`](kmc3d/slab.py#L107) construye unas `MontyRates` a partir
de (a_mu, b_E).

**U^moth ≠ 0.** Con la interacción con la fase madre, sale
ΔU − ΔU_i = (1 − U^moth/U^cryst)·(U_i − U^cryst). Equivale a **multiplicar todas las φ
del grafo por 1 − U^moth/U^cryst**, que es [`BasisGraph.scaled`](kmc3d/basis_graph.py#L204).
No hizo falta añadir ningún parámetro nuevo a las tasas. En las grasas, U^moth = 0 y ΔV = 0
(§3.1 del artículo), y Δμ se varía solo a través de la entropía.

#### 3.1.2 Muestreo y tiempo (§2.2)

MONTY usa el *n-fold way* de Bortz, Kalos y Lebowitz: sin rechazo, eligiendo cada evento
con probabilidad proporcional a su tasa. El paso de tiempo es Δt = −τ ln R / Q (ec. 14),
con R aleatorio en (0, 1) y Q la suma de todas las tasas. Como Q y R no están
correlacionados, MONTY lo sustituye por su media, **Δt = τ/Q** (ec. 16), y argumenta que
así se reducen las fluctuaciones de la velocidad.

En [`SlabKMC`](kmc3d/slab.py#L144), `time_mode="bkl"` (por defecto) da Δt = −ln u / W
(ec. 14) y `time_mode="media"` da la ec. 16. **S no depende del tiempo** (solo cuenta
eventos), así que la elección no afecta a ninguna curva de la validación. Solo afecta a R,
y en media no la cambia.

#### 3.1.3 La condición STS (§2.3)

El texto de MONTY dice:
- la condición SOS (*solid-on-solid*) no se puede aplicar porque, en una estructura
  general, «el concepto de altura ya no está definido»;
- en su lugar usa la condición **STS**: una GU solo se une a la superficie formando
  **al menos un enlace**, y eso «permite salientes e inclusiones»;
- «para mantener el equilibrio en Δμ = 0, también se prohíbe despegar una GU
  totalmente enlazada (de volumen)».

En `SlabKMC`:
- **unión** en un sitio vacío con al menos un vecino ocupado (código ≠ 0);
- **despegue** de una GU con al menos un vecino vacío (código ≠ lleno);
- **hueco cerrado** (vacío con todos los vecinos ocupados): el texto admite inclusiones y
  no prohíbe llenarlas, así que se llena. Es `allow_enclosed=True`, el valor por defecto
  en el slab.

`KMC3D` usa la regla contraria (D4: un hueco cerrado no se llena). En el §9.4 se ve que
la regla de `KMC3D` **rompe la simetría partícula-hueco**, y que la de MONTY la conserva.
Con ese resultado, el autor decidió el **2026-11-24** que el slab siga a MONTY
(`allow_enclosed=True` por defecto) y que `KMC3D` siga con `False`.

#### 3.1.4 Celda de capa y grafo cristalino (§2.4)

- **Celda de capa.** Para simular la cara (hkl), MONTY transforma la celda en una
  **celda de capa** (*slice cell*): la (001) del sistema de simulación es la dirección
  de crecimiento, paralela al vector recíproco (hkl), y el contorno periódico va según
  [100] y [010]. La celda de capa tiene **el mismo volumen** que la original y **los
  ángulos lo más cercanos posible a 90°**. Como la simetría se pierde al cambiar de
  celda, **cada GU de la celda de capa se trata como única**.
  → [`slice_cell`](kmc3d/basis_graph.py#L532) (ver §5.1).
- **Formato `.cfg`** (el de FACELIFT): da la energía de interacción entre pares de GU,
  que es la energía que se libera al traerlas desde el infinito hasta sus posiciones
  cristalográficas.
  → [`BasisGraph`](kmc3d/basis_graph.py#L108), con sus `bonds` (i, j, desplazamiento de
  celda, φ).
- **Tabla de consulta.** Para elegir eventos, MONTY indexa una tabla con **la
  representación binaria de un entero cuyos bits son el estado (formado o no) de cada
  enlace**. En total hay N_conf = Σ_i 2^{l_i} configuraciones (ec. 4).
  → En `SlabKMC`, el «código» de un sitio es exactamente esa **máscara de bits** (bit k =
  el vecino k está ocupado), y la clase de un sitio es (código, subred, tipo de evento).

#### 3.1.5 Fuerza impulsora (§2.5)

Δμ/kT = ln(a/a_eq) ≈ σ (ecs. 17–18). Las Figs. 2–4 dan Δμ en kcal/mol, así que todo el
código acepta `delta_mu` (en kT) o `delta_mu_kcal` (en kcal/mol, junto con `T`). La
conversión usa R = 8.314462618/4184 kcal/(mol·K)
([`R_KCAL`](kmc3d/basis_graph.py#L58), [`kcal_to_kT`](kmc3d/basis_graph.py#L64),
[`kT_to_kcal`](kmc3d/basis_graph.py#L69)): RT = 0.6220 kcal/mol a 313 K y 0.5962 a 300 K,
es decir, 1 kcal/mol = 1.608 kT y 1.677 kT. Por ejemplo, la E_cr de β-16.16.16, 88.25
kcal/mol, son 141.9 kT.

#### 3.1.6 Medidas (§2.6 y apéndice B)

- **Velocidad** de la cara (ec. 20): R_hkl = d_hkl·(N_growth − N_etch)/(N_slice·t).
  N_slice es el número de GU de una capa de la caja y t es el tiempo de la etapa de
  muestreo (ec. 21).
- **Fracción de adhesión** (ec. 22): S_hkl = (N_growth − N_etch)/N_growth. El artículo
  avisa de que esta definición es la tradicional del modelo de lluvia aleatoria (λ = 0),
  pero la usa con λ = ½.
- **Interpretación** (§2.6): con crecimiento por nucleación 2D (sin dislocaciones), la
  curva S(Δμ) tiene forma de S y «la transición de rugosidad está marcada por una subida
  brusca de 0 a 1». El arranque lo fija la energía libre de borde γ de los núcleos 2D.
  El apéndice B relaciona R y S: R = τ⁻¹·d·⟨N_growable⟩/N_slice·S·e^{βΔμ}.

→ [`SlabKMC.sticking_fraction`](kmc3d/slab.py#L627) y
[`SlabKMC.growth_rate`](kmc3d/slab.py#L636), contando N_growth y N_etch desde
[`reset_counters`](kmc3d/slab.py#L613).

#### 3.1.7 Protocolos de las grasas (§3.1)

| | β-16.16.16 | β′-10.12.10 y β′-16.16.14 |
|---|---|---|
| Superficie | 40 × 40 celdas de capa | 50 × 50 |
| Equilibrado | 10⁵ eventos | 2·10⁵ |
| Muestreo | 10⁵ eventos | 10⁶ |
| T | 313 K | 300 K |
| λ1, λ2 | ½, ½ | ½, ½ |
| U^moth, ΔV | 0, 0 | 0, 0 |

→ [`MONTY_PROTOCOLS`](kmc3d/monty.py#L45) y el campo `protocolo` de cada JSON.

El artículo comenta además que las simulaciones de β (más cortas) muestran a veces
«protuberancias» antes del arranque de las curvas: no son físicas, sino falta de
estadística, porque los núcleos solo alcanzan el tamaño crítico de vez en cuando.

#### 3.1.8 Fig. 1: morfologías de energía de unión

Fila superior: las morfologías calculadas, que según el pie de figura salen del módulo de
energía de unión de Cerius² (cortes planos y campo de fuerzas completo). Fila inferior:
los cristales experimentales. Se tomaron las caras de la fila superior
([`FIG1_MONTY`](scripts/transcribir_grasas.py#L476)):
- β-16.16.16: (001), (-213), (-111), (20-3) y (30-5);
- β′-10.12.10: (002), (101) y (112);
- β′-16.16.14: (001), (110) y (60-2).

Se usan para comparar la forma del poliedro (notebook 03, §3.2).

#### 3.1.9 Figs. 2–4 y el texto del §3.2

Las curvas S(Δμ) de cada grasa (imágenes `images/page_5_{0,1,2}.jpg`) se digitalizaron
(§6.2). Del texto se tomaron:
- **Grupos de curvas y sus umbrales:**
  - β-16.16.16: las rugosas {1-11}, {1-10} y {111} a Δμ muy bajo, con curvas de caras
    opuestas que coinciden; el grupo grande a unos 7 kcal/mol; las laterales a unos 13;
    la basal (001) a unos 60, fuera del eje;
  - β′-10.12.10: las laterales (101), (200) y (201) a unos 12 kcal/mol; (211) a 2; la
    basal (002) a unos 43;
  - β′-16.16.14: la mayoría de las caras se vuelven rugosas a Δμ bajo y juntas; la (001)
    a 62.
- **Cocientes de umbrales**, que MONTY usa como medida semicuantitativa de la forma
  del cristal: lateral : basal = 13 : 60 (β-16.16.16) y 12 : 43 (β′-10.12.10);
  superior : lateral = 7 : 13 y 2 : 12.
- **El «tejado»:** (2-1-3) y (2-1-2) parecen caras estables, pero durante el
  equilibrado forman un patrón de tejado truncado por {001} y {2-1-1}, y crecen a la
  velocidad de la más rápida de las dos.

La tabla de referencia separa los grupos más finamente que el texto, porque las figuras
dejan ver subgrupos; por ejemplo, el «grupo grande» de β-16.16.16 son los grupos 4 y 5
de la tabla (§7.1).

#### 3.1.10 Lo que el artículo de MONTY no da

Ni las **energías de enlace** ni las **posiciones** de las GU. El artículo remite a sus
refs. 16 y 17 (Hollander et al. 1999 y 2003), que calcularon los grafos con CVFF en
Cerius², y a las refs. 35–37 para las estructuras.

### 3.2 Hollander et al. 2003 (ref. 17 de MONTY)

F. F. A. Hollander, S. X. M. Boerrigter, J. van de Streek, P. Bennema y H. Meekes,
*J. Phys. Chem. B* **107**, 5680 (2003), en `references/papers/Hollander2003/`. Contiene
los grafos de **las tres grasas**, así que no hizo falta la ref. 16 (1999, de pago).

**Tabla 1: celdas** (las que usa MONTY):

| Grasa | Grupo | a, b, c (Å) | α, β, γ (°) | Z (GU por celda) |
|---|---|---|---|---|
| β-16.16.16 | P-1 | 14.0, 5.4, 46.8 | 74.5, 121.7, 124.3 | 2 |
| β′-10.12.10 | I c 2 a | 22.8, 5.7, 57.4 | 90, 90, 90 | 8 (4 primitiva) |
| β′-16.16.14 | C2 | 16.5, 7.5, 81.6 | 90, 90.3, 90 | 8 (4 primitiva) |

**Tabla 2: energías de enlace**, en kcal/mol. «Mi.Mj [uvw]» es el enlace de la molécula
i de la primera celda a la molécula j de la celda [uvw]. La energía publicada es negativa,
y aquí se usa φ > 0. Se transcribió en [`TABLA2`](scripts/transcribir_grasas.py#L63):

| Enlace | β-16.16.16 | β′-10.12.10 | β′-16.16.14 |
|---|---|---|---|
| p (p_A) | M1.M1 [0-10], 32.6 | M1.M1 [0-10], 26.3 | M3.M3 [0-10], 15.7 |
| p_B | | | M8.M8 [0-10], 17.0 |
| q1 (q) | M1.M2 [000], 24.0 | M1.M6 [0-10], 19.5 | M7.M4 [010], 22.8 |
| q2 | M1.M2 [0-10], 28.6 | | M7.M4 [000], 40.8 |
| r1 (r) | M1.M2 [-110], 24.3 | M1.M7 [-1-10], 16.1 | M8.M7 [010], 20.8 |
| r2 | M1.M2 [-100], 29.1 | | M8.M7 [000], 40.7 |
| u | | | M2.M6 [-100], 8.84 |
| v | | | M1.M5 [010], 8.37 |
| x | | | M2.M6 [-1-10], 2.70 |
| y | | | M1.M5 [000], 2.68 |
| s1 (s) | M1.M2 [0-1-1], 2.5 | M2.M7 [000], 1.4 | |
| s2 | M1.M2 [00-1], 2.8 | | |
| s_A | | | M1.M7 [-100], 1.67 |
| s_B | | | M1.M8 [10-1], 1.17 |

El OCR de esta tabla no sirve: pierde las barras de los índices ([0·10] en vez de [0-10],
[110] en vez de [-1-10]) y lee algún número mal (−26.5 en vez de −26.3). La
transcripción se hizo sobre la imagen. Al escribir este documento se volvieron a comparar
los 23 enlaces de `TABLA2` con la imagen de la página (`result_with_boxes_3.jpg`), y
todos coinciden.

**Tabla 3: caras con al menos una red conexa**, su E_att (en kcal/mol, con el signo
cambiado) y el número de redes. Se copió en [`TABLA3`](scripts/transcribir_grasas.py#L80)
y se usa **solo para comprobar** los grafos. Las caras se clasifican en B (basales),
S (laterales) y T (superiores).

**Texto.**
- §3.3: las redes conexas se calcularon con FACELIFT y las reglas de selección BFDH; por
  ejemplo, (0k0) con k par en la red I.
- §4.3, sobre β′-10.12.10: «las topologías de enlace de las redes conexas más estables
  de estas dos caras [(1-12) y (2-11)] son exactamente idénticas». Esta frase decidió
  el etiquetado (§4, decisión 12).
- Pie de la Tabla 2: los índices de β-16.16.16 difieren de los de la ref. 1 «por otra
  elección de celda». Pie de la Tabla 3: para 16.16.16, «el etiquetado se ha adaptado»
  respecto a la ref. 1. Las dos notas son coherentes con la discrepancia del marco (§7.4,
  punto 1).

### 3.3 Boerrigter et al. 2002 (ref. 34 de MONTY)

En `references/papers/Boerrigter2001/` está *Cryst. Growth Des.* **2**, 51 (2002),
sobre las agujas de β′-10.12.10. Se leyó la cabecera, pero el código no la usa.

### 3.4 Estructuras cristalinas

Hollander no da coordenadas. En `SlabKMC`, las posiciones solo deciden la altura de cada
GU sobre los planos (hkl) y, con ellas, el **corte plano inicial** de la superficie. La
dinámica depende solo del grafo (quién se enlaza con quién y con qué energía). Origen de
las posiciones:
- **β-16.16.16:** COD 2003033 (tripalmitina, P-1; van Langevelde et al., *Acta Cryst.
  B* **55**, 114, 1999). Centros de masa de los átomos pesados, en la celda
  (a+b, −a, −2a−2b+c) de COD, con el origen en un centro de inversión elegido para que
  los enlaces de la Tabla 2 sean contactos: p = 5.4 Å; q y r de 7 a 11 Å, con los más
  fuertes (q2 y r2) más cortos; s1 y s2 a unos 50 Å.
- **β′-10.12.10:** COD 2102198 (I b a 2; *Acta Cryst. B* **56**, 1103, 2000), con
  a_H = b, b_H = c y c_H = a de COD, lo que da el grupo I c 2 a.
- **β′-16.16.14:** no hay estructura publicada. Es una **reconstrucción** (§6.1).

Los CIF no se guardan en el repositorio: bastan los números de COD.

### 3.5 Registro de la búsqueda de fuentes

`data/monty2004/README.md` conserva la búsqueda del 2026-11-24, antes de tener la
ref. 17:
- Hollander 1999 y 2003: ACS, de pago;
- un PDF del repositorio de Radboud, que responde 403 a clientes automáticos;
- la tesis de Hollander (2001), de la que solo hay un resumen público;
- el propio MONTY y sus `.cfg`, con licencia académica pidiéndola al grupo de Nijmegen;
- las estructuras en IUCr/CSD.

Calcular energías de par con un campo de fuerzas quedaba fuera del alcance (D3). Se
resolvió el 2026-11-25, cuando la ref. 17 estuvo en `references/papers/Hollander2003/`.

---

## 4. Decisiones tomadas

| # | Decisión | Por qué | Dónde |
|---|---|---|---|
| 1 | Motor de superficie nuevo (`SlabKMC`) en vez de adaptar `KMC3D` | MONTY simula una cara periódica; `KMC3D` tiene trayectorias congeladas con hashes | `kmc3d/slab.py` |
| 2 | Grafo con base nuevo (`BasisGraph`), con conversión desde `CrystalGraph` | las grasas tienen Z = 2 y 8; `CrystalGraph` admite una GU | [`from_crystal_graph`](kmc3d/basis_graph.py#L222) |
| 3 | `MontyRates(λ1, λ2)` = `SplitRates(1 − λ2, λ1)` | es la misma familia; así se reutiliza lo ya validado | [`MontyRates`](kmc3d/slab.py#L71) |
| 4 | `allow_enclosed=True` en el slab (reglas STS de MONTY) | el texto admite inclusiones; conserva la simetría partícula-hueco | **decisión del autor, 2026-11-24**; `KMC3D` sigue con `False` |
| 5 | Δt BKL por defecto; la ec. 16 como opción | S no depende de t; la ec. 16 está disponible para comparar R | `time_mode` |
| 6 | U^moth = 0 y ΔV = 0 | lo que usó MONTY en las grasas; U^moth ≠ 0 equivale a escalar las φ | [`scaled`](kmc3d/basis_graph.py#L204) |
| 7 | Celda de capa con u y v reducidas por Lagrange-Gauss y w lo más corto posible | es la receta de MONTY (mismo volumen, ángulos cercanos a 90°) | [`slice_cell`](kmc3d/basis_graph.py#L532) |
| 8 | Superficie inicial: el corte plano de menor E_cut, no la red conexa | es lo que se puede calcular sin búsqueda topológica; el equilibrado relaja el resto | [`best_termination`](kmc3d/basis_graph.py#L434) |
| 9 | Índices no coprimos: se simula la dirección reducida | la orientación es la misma; R usa d de la dirección reducida | [`growth_rate`](kmc3d/slab.py#L636) |
| 10 | Energías de la **Tabla 2** de Hollander, no las que reproducen su Tabla 3 | con las de la Tabla 3, los grupos 1–3 de β-16.16.16 se alejan de MONTY (§12.3) | JSON |
| 11 | Marco de β-16.16.16: celda (a, −b, −c) de la de las Tablas 2 y 3 | así los índices son los de MONTY, la celda es dextrógira y tiene la métrica de la Tabla 1 | [`GRASAS`](scripts/transcribir_grasas.py#L144) |
| 12 | Etiquetado de β′-10.12.10 con el enlace s a 25.0 Å | es el único que da a (1-12) y (2-11) la misma red conexa (§4.3 de Hollander) | ídem |
| 13 | Posiciones reconstruidas para β′-16.16.14 | no hay estructura publicada; solo deciden el corte inicial | [`posiciones_16_16_14`](scripts/transcribir_grasas.py#L116) |
| 14 | Comparación por grupos en S = ½; basales en S = 0.1 frente al texto | S = ½ es el punto mejor definido de la figura; las basales no tienen curva legible | [`compare_with_reference`](kmc3d/monty.py#L283) |
| 15 | Tolerancia: max(20 %, 1 kcal/mol) | la incertidumbre de digitalización y de la propia MONTY; el ±1 evita exigir un 20 % a umbrales cercanos a 0 | ídem |
| 16 | Semilla 1 en toda la rejilla; semillas 2 y 3 solo en la zona de subida | las mesetas no aportan a los cruces y se ahorra cómputo | `run_monty.py --solo-subida` |
| 17 | Reconstruir el Fenwick si la mayor tasa restada supera 10⁶ veces el total | corrige un error de redondeo que aparecía con las energías de las grasas; no cambia la física | [`_CANCEL`](kmc3d/slab.py#L68) |

---

## 5. El código nuevo

### 5.1 `kmc3d/basis_graph.py`: el grafo con base

**Unidades.** [`R_KCAL`](kmc3d/basis_graph.py#L58),
[`kcal_to_kT`](kmc3d/basis_graph.py#L64) y [`kT_to_kcal`](kmc3d/basis_graph.py#L69).

**Estructuras.**
- [`BasisBond`](kmc3d/basis_graph.py#L75): un enlace (i, j, desplazamiento de celda,
  φ, etiqueta), de la GU i de la celda 0 a la GU j de la celda `shift`.
  [`canonical`](kmc3d/basis_graph.py#L92) da una clave única para el enlace y su inverso,
  y así se detectan los repetidos.
- [`Slot`](kmc3d/basis_graph.py#L99): un vecino de una subred, visto desde ella.
- [`BasisGraph`](kmc3d/basis_graph.py#L108): celda, posiciones fraccionarias de la base,
  enlaces, unidades ("kT" o "kcal/mol"), nombre, notas y etiquetas.
  [`__init__`](kmc3d/basis_graph.py#L111) rechaza una base vacía o sin enlaces, y los
  enlaces con GU fuera de la base, con φ ≤ 0 o repetidos (también como inverso). El
  propio `BasisBond` rechaza un enlace de una GU consigo misma en la misma celda.

**Energías.**
- [`slots(s)`](kmc3d/basis_graph.py#L163): los vecinos de la subred s.
- [`full_energy(s)`](kmc3d/basis_graph.py#L171): la energía de una GU totalmente
  enlazada.
- [`lattice_energy`](kmc3d/basis_graph.py#L176): E_cr = Σφ/Z, la U^cryst de MONTY.
- [`kink_energy`](kmc3d/basis_graph.py#L181): el mismo valor.
- [`bond_vector`](kmc3d/basis_graph.py#L185) y [`bond_table`](kmc3d/basis_graph.py#L191):
  el vector cartesiano y la longitud de cada enlace, para comprobar que los enlaces de la
  Tabla 2 son contactos razonables.

**Construcción.**
- [`from_crystal_graph`](kmc3d/basis_graph.py#L222): convierte un `CrystalGraph` (Z = 1).
  Es como Kossel y la β-hematina de prueba entran en el slab.
- [`supercell(n1, n2, n3)`](kmc3d/basis_graph.py#L227): el mismo cristal descrito con
  una celda n1·n2·n3 veces mayor. Sirve para probar el código con base > 1 sin datos
  externos (§9.6).
- [`from_centers`](kmc3d/basis_graph.py#L259): el constructor pensado para transcribir
  tablas publicadas.
  - Recibe las moléculas independientes, las operaciones de simetría (W, t) y, para cada
    enlace, la molécula de origen y la **posición fraccionaria del centro vecino**.
  - Completa la base con las imágenes por simetría, reducidas a [0, 1) y sin repetir;
    las nuevas se etiquetan `M1_op1`, etc.
  - Replica cada enlace con cada operación, localiza los dos extremos en la base (la
    función interna `locate`) y descarta los repetidos con `canonical`.
  - Si un vecino no coincide con ninguna GU, da error: así se detecta un [uvw] mal
    transcrito.
- [`scaled`](kmc3d/basis_graph.py#L204) y [`to_kT`](kmc3d/basis_graph.py#L210):
  escalan las energías; `to_kT(T)` divide entre RT.
- [`to_dict`](kmc3d/basis_graph.py#L325), [`from_dict`](kmc3d/basis_graph.py#L334),
  [`to_json`](kmc3d/basis_graph.py#L347) y [`from_json`](kmc3d/basis_graph.py#L355):
  serialización. Un `to_dict()` se puede pasar como grafo a una tarea de `run_parallel`.

**Capas (Hartman-Perdok con cortes planos).**
- [`heights`](kmc3d/basis_graph.py#L362): z_s = (hkl)·x_s, en unidades de d_hkl.
- [`d_spacing`](kmc3d/basis_graph.py#L366): **no reduce los índices** (d_002 = d_001/2).
- [`cut_candidates`](kmc3d/basis_graph.py#L391): los cortes candidatos están a medio
  camino entre alturas consecutivas de GU, en [0, n) con n = mcd(hkl).
- [`slice_energies(hkl, z0)`](kmc3d/basis_graph.py#L402): para la capa [z0, z0 + 1),
  cuenta por columna (celda 2D) con la función interna `count_in`:
  - n_slice: las GU de la capa;
  - E_slice: los enlaces internos de la capa, por GU;
  - E_att: los enlaces de la capa hacia abajo, por GU;
  - E_cut: los enlaces que cruzan el plano z0.
- [`best_termination`](kmc3d/basis_graph.py#L434): el corte de menor E_cut; si empatan,
  el de mayor E_slice.
- [`face_table`](kmc3d/basis_graph.py#L451): una tabla con todo lo anterior para una
  lista de caras.

**Celda de capa.**
- [`_ext_gcd`](kmc3d/basis_graph.py#L474): el algoritmo de Euclides extendido.
- [`_unimodular_completion(h0)`](kmc3d/basis_graph.py#L486): una matriz entera U con
  det ±1 y h0·U = (0, 0, 1). Se reduce h0 a (0, 0, 1) con operaciones de columna
  (Euclides) aplicadas también a la identidad. Las dos primeras columnas cumplen
  h0·u = h0·v = 0 (están en el plano) y la tercera, h0·w = 1.
- [`_gauss_reduce`](kmc3d/basis_graph.py#L517): la reducción de Lagrange-Gauss de (u, v)
  con la métrica real G = M·Mᵀ. Da los vectores más cortos del plano y el ángulo más
  cercano a 90°.
- [`slice_cell(hkl, cell)`](kmc3d/basis_graph.py#L532): junta todo.
  - Reduce los índices y completa la base.
  - Reduce u y v.
  - Acorta w restándole la combinación entera de u y v más cercana a su proyección
    sobre el plano (prueba las cuatro esquinas del suelo y el techo).
  - Si hace falta, cambia el signo de v para que det = +1.
  - Resultado: una base entera unimodular (mismo volumen que la celda) con u y v en el
    plano y w lo más cerca posible de la normal. Es la celda de capa de MONTY.

### 5.2 `kmc3d/slab.py`: el motor de superficie

**[`MontyRates`](kmc3d/slab.py#L71)**: ver §3.1.1. Valida que λ1, λ2 ∈ [0, 1]. Usa
`_safe_exp` de `src.common.numerics`, que recorta el exponente a ±700 para que
`exp` no desborde. [`to_dict`](kmc3d/slab.py#L131) lo describe con `kind = "monty"`.

**[`SlabKMC`](kmc3d/slab.py#L144)**. El constructor
([`SlabKMC.__init__`](kmc3d/slab.py#L147)) recibe:
- `graph` (en kT; si no, da error), `hkl` y `rates`;
- `size = (L1, L2)`, por defecto 40 × 40;
- `rng_seed`, `depth`, `allow_enclosed` (True), `time_mode` ("bkl"), `time_scale`;
- `termination`, `room` (8), `rebuild_every` (20 000) y `buffer_size` (4096).

Pasos del constructor:
1. **Celda de capa.** B = `slice_cell(h0)`, con h0 los índices reducidos. Las posiciones
   de la base pasan a coordenadas de la celda de capa: (α, β, z) se reducen a [0, 1)³, y
   la altura de la GU s es z_s.
2. **Vecinos.** Cada enlace del grafo se expresa como (j, Δa, Δb, Δc, φ) en la celda de
   capa. Una subred puede tener **como mucho 62 enlaces**, porque el código es un
   entero de 64 bits con signo; las grasas tienen como mucho 12.
3. **`reach`**: el mayor |Δc|, es decir, cuántas capas puede cruzar un enlace.
4. [`_check_periodic_images`](kmc3d/slab.py#L259): con la caja L1 × L2, dos enlaces de
   una GU no pueden caer en el mismo sitio, ni un enlace en la propia GU. Si pasa, la
   caja es demasiado pequeña y da error.
5. **`_rev`**: para cada enlace k de la subred s hacia (j, Δ), el índice del enlace
   inverso, el de j hacia (s, −Δ). Hace falta para actualizar el código del vecino.
6. **Estado inicial**:
   - abajo, `frozen = reach` capas congeladas (siempre ocupadas; nunca se eligen);
   - encima, `depth = 2·reach + 3` capas llenas que sí pueden cambiar;
   - la superficie inicial es plana, cortada en `best_termination`;
   - por encima, 2·reach + 2 + `room` capas vacías.

**Índices y códigos.**
- Índice plano de un sitio: ((c·L1 + a)·L2 + b)·nb + s, con c el índice más lento. La
  caja crece hacia arriba **solo añadiendo memoria al final**.
- [`_neighbor_tables`](kmc3d/slab.py#L270): para cada subred, el desplazamiento plano de
  cada vecino. Lejos del borde de la caja es el mismo para todas las columnas, que
  comparten una lista; las columnas del borde tienen la suya, con el contorno periódico.
- [`_codes_from_occupancy`](kmc3d/slab.py#L302): calcula todos los códigos de golpe con
  `np.roll`. Los vecinos que quedan por debajo de la caja cuentan como ocupados
  (cristal) y los de encima, como vacíos.

**Clases (*n-fold way*).** [`_install`](kmc3d/slab.py#L322) construye todo a partir de
una ocupación:
- **elegibles para unión**: los sitios vacíos con código ≠ 0, y con código ≠ lleno si
  `allow_enclosed=False`;
- **elegibles para despegue**: los ocupados con código ≠ lleno;
- el sustrato congelado nunca es elegible;
- **clave de clase** = (código·nb + s)·2 + tipo. La tasa solo depende de (s, código), a
  través de x = E(s, código) − E_cr ([`site_energy`](kmc3d/slab.py#L374), con caché);
- cada clase guarda su lista de miembros, y el peso de la clase (miembros × tasa) va en
  un **árbol de Fenwick** ([`_new_class`](kmc3d/slab.py#L386),
  [`_exact_weights`](kmc3d/slab.py#L401), [`_rebuild_weights`](kmc3d/slab.py#L404)).

**Un evento** ([`step`](kmc3d/slab.py#L511) y [`_make_hot_path`](kmc3d/slab.py#L409),
que prepara funciones con variables locales para que sean más rápidas):
1. Si hace falta, reconstruye el Fenwick (ver «precisión» más abajo).
2. Avanza el tiempo: Δt = −ln(1 − u1)/W en modo "bkl" o 1/W en modo "media".
3. Elige la clase con u2·W en el Fenwick y, dentro de ella, un miembro uniforme con u3.
   Los aleatorios salen de un búfer ([`_uniforms`](kmc3d/slab.py#L488)).
4. [`flip`](kmc3d/slab.py#L466): cambia la ocupación y suma o resta el bit inverso
   (`1 << rev[k]`) en el código de cada vecino.
5. [`reclass`](kmc3d/slab.py#L429): pasa el sitio y sus vecinos a su clase nueva. Los
   quita de la vieja con *swap-and-pop* (O(1)) y crea clases nuevas cuando hace falta.
6. Ajusta la caja:
   - tras una unión, si la superficie queda a menos de 2·reach + 2 capas del techo,
     [`_grow_top`](kmc3d/slab.py#L556) añade `room` capas vacías al final, sin
     reconstruir nada;
   - tras un despegue cerca del sustrato congelado,
     [`_grow_bottom`](kmc3d/slab.py#L570) añade `room` capas llenas por debajo y lo
     reconstruye todo (es poco frecuente).
7. Cada `rebuild_every` eventos, reconstruye el Fenwick desde los pesos exactos.

**Precisión numérica** (añadida el 2026-11-25, al lanzar las grasas).
- **El problema.** Con energías de decenas de kT, las tasas de las clases van de ~10⁻³⁵ a
  ~10¹³. Cuando un adátomo (tasa ~10¹⁰) se une, su peso se **resta** del árbol, y el
  total puede quedar en ~10⁻³. El residuo de redondeo de esa resta es comparable al
  total: la elección se sesgaba y acababa eligiendo una clase vacía o una posición sin
  clase. Con β-16.16.16, cara (0-10), Δμ = 8 kcal/mol y semilla 1, daba `IndexError` en el
  evento 46 440.
- **La solución.**
  - `reclass` guarda la mayor tasa restada desde la última reconstrucción (`_peak`).
  - `step` reconstruye el árbol antes de elegir si esa tasa supera
    [`_CANCEL`](kmc3d/slab.py#L68) = 10⁶ veces el total. Con doble precisión (~10⁻¹⁶), el
    residuo queda por debajo de 10⁻¹⁰ del total.
  - Como red de seguridad, si `find` cae en una clase vacía o fuera de rango,
    [`_exact_class`](kmc3d/slab.py#L496) elige con una búsqueda lineal exacta.
- **Qué no cambia.** La física. El test es
  [`test_rounding_with_strong_bonds`](tests/test_slab.py#L228).
- **`KMC3D`.** Actualiza su árbol de la misma forma y no se tocó (está congelado).
  Recurre a la selección exacta si la clase está vacía, pero no corrige la pérdida de
  precisión del total. Solo importa si las tasas abarcan muchos órdenes de magnitud
  (`PLAN_3DkMC.md` §11.4).

**Ejecución y medidas.**
- [`run`](kmc3d/slab.py#L588): para tras `max_events` eventos, al llegar a `t_end`, o si
  no quedan eventos.
- [`reset_counters`](kmc3d/slab.py#L613): abre una etapa de medida (el muestreo tras el
  equilibrado).
- [`n_growth`](kmc3d/slab.py#L618) y [`n_etch`](kmc3d/slab.py#L623): las uniones y los
  despegues de la etapa.
- [`sticking_fraction`](kmc3d/slab.py#L627): S, la ec. 22.
- [`stage_time`](kmc3d/slab.py#L632): la duración de la etapa.
- [`growth_rate`](kmc3d/slab.py#L636): R = d_h0·(N_g − N_e)/(L1·L2·Z·t), la ec. 20 con la
  capa de la dirección reducida. Para índices no coprimos da lo mismo que d_hkl/N_slice.
- [`set_delta_mu`](kmc3d/slab.py#L649): cambia Δμ sin reconstruir la superficie.
- [`mean_height`](kmc3d/slab.py#L666): las capas crecidas, (N − N_inicial)/(L1·L2·Z).
- [`height_map`](kmc3d/slab.py#L671): la altura z = c + z_s de la GU más alta de cada
  columna, respecto de la inicial.
- [`roughness`](kmc3d/slab.py#L687): W, la desviación típica de ese mapa.
- [`occupancy_array`](kmc3d/slab.py#L662), `occupied_cartesian`,
  [`class_table`](kmc3d/slab.py#L704), `stats` e `history_frame`: consultas y
  diagnóstico.

**Comprobación y guardado.**
- [`validate`](kmc3d/slab.py#L734) reconstruye el estado desde cero con la ocupación
  actual. Comprueba que coinciden los códigos, las clases con sus miembros, las
  posiciones dentro de las clases y el peso total del Fenwick (a 10⁻⁹), que N cuadra con
  la ocupación y que hay sitio por encima. Es caro, así que solo lo usan los tests.
- [`__getstate__`](kmc3d/slab.py#L766) y [`__setstate__`](kmc3d/slab.py#L774): pickle
  guarda la ocupación y reconstruye las estructuras al cargar. El orden interno de las
  clases cambia, así que la continuación es estadísticamente equivalente pero **no
  idéntica bit a bit**.

### 5.3 `kmc3d/monty.py`: curvas, umbrales y comparación

- [`DATA_DIR`](kmc3d/monty.py#L42): `data/monty2004/`.
- [`MONTY_PROTOCOLS`](kmc3d/monty.py#L45): "beta" y "beta_prime" (§3.1.7).
- [`load_graph_file`](kmc3d/monty.py#L56) lee dos formatos de JSON. Si tiene
  `bonds_by_position`, es el formato de transcripción y pasa por `from_centers`; si no,
  es el de `to_dict`. Devuelve también los metadatos (protocolo, caras, fuente...).
- [`graph_from_params`](kmc3d/monty.py#L83): el grafo de una tarea. Puede ser "kossel"
  (con `phi`), "beta_hematin" (prueba), la ruta a un JSON o un dict. Si está en kcal/mol,
  lo pasa a kT con `T`, y aplica `supercell` si se pide.
- [`delta_mu_kT`](kmc3d/monty.py#L112): Δμ/kT a partir de `delta_mu` o de
  `delta_mu_kcal` y `T`.
- [`sticking_point(params)`](kmc3d/monty.py#L119): **un punto de una curva**, la función
  que se lanza en paralelo.
  - Construye el grafo, las tasas y el `SlabKMC`.
  - Corre `n_equil` eventos, llama a `reset_counters()` y corre `n_sample` eventos.
  - Devuelve los parámetros más Δμ en kT y en kcal/mol, S, R, N_growth, N_etch, las capas
    crecidas, W, H, Z, E_cr, los segundos y los eventos por segundo.
  - Con `keep_map`, también el mapa de alturas final.
- [`sticking_grid`](kmc3d/monty.py#L159): la lista de tareas cara × Δμ × semilla.
- [`results_frame`](kmc3d/monty.py#L178): los resultados como DataFrame, sin los mapas.
- [`mean_curves`](kmc3d/monty.py#L186): S medio, desviación típica, número de semillas y
  error típico por (cara, Δμ).
- [`crossing`](kmc3d/monty.py#L194): el primer Δμ en que la curva llega a un nivel, por
  interpolación lineal. Da NaN si no llega y el primer x si ya empieza por encima.
- [`onset_table`](kmc3d/monty.py#L215): Δμ en S = 0.1, 0.5 y 0.9 para cada cara.
- [`refine_points`](kmc3d/monty.py#L228): propone Δμ nuevos en los tramos de subida.
  Está disponible, pero los barridos usaron `--solo-subida` (§6.3).
- [`group_faces`](kmc3d/monty.py#L250): agrupa caras con umbrales parecidos (12 %
  relativo), como los grupos de las figuras.
- [`load_reference`](kmc3d/monty.py#L272): lee `referencia_figuras.csv`.
- [`compare_with_reference`](kmc3d/monty.py#L283), para cada grupo de la referencia:
  - si hay valor digitalizado en S = 0.5, compara la **media** de Δμ(S = 0.5) de las
    caras simuladas del grupo;
  - si no (las basales), compara Δμ(S = 0.1) con el umbral del texto;
  - cumple si |sim − ref| ≤ max(1 kcal/mol, 20 %·ref);
  - da también `sim_rango` (la dispersión dentro del grupo), que sirve para ver si un
    grupo «cumple» de media pero está partido.
- [`order_agreement`](kmc3d/monty.py#L316): la fracción de pares de grupos que salen en
  el mismo orden que en MONTY. Solo cuenta los pares cuyos valores de referencia difieren
  más de un 5 %.
- [`plot_sticking`](kmc3d/monty.py#L334): las curvas S(Δμ) con barras de error, con el
  estilo de las Figs. 2–4.

---

## 6. Los scripts

### 6.1 `scripts/transcribir_grasas.py`: los grafos de las grasas

Genera `data/monty2004/<grasa>.json` y `comprobacion_grafos.csv`, y los comprueba.
`--solo-comprobar` imprime las tablas sin escribir nada. Contenido:

**Datos copiados del artículo.** [`TABLA2`](scripts/transcribir_grasas.py#L63) y
[`TABLA3`](scripts/transcribir_grasas.py#L80), tal cual (en el marco de Hollander).

**Simetría.**
- [`OPS_P1BAR`](scripts/transcribir_grasas.py#L98): la identidad y la inversión.
- [`OPS_IC2A`](scripts/transcribir_grasas.py#L104): las cuatro operaciones de I c 2 a
  (binario según b) más el centrado (½, ½, ½). Salen de las de COD 2102198 (I b a 2)
  con el cambio de ejes.
- [`OPS_C2`](scripts/transcribir_grasas.py#L107): C 1 2 1 con el centrado (½, ½, 0).

**Reconstrucción de β′-16.16.14.**
[`posiciones_16_16_14(x3, x8)`](scripts/transcribir_grasas.py#L116):
- M3 (tipo A) y M8 (tipo B) son parámetros libres;
- M7 = C(M3) y M4 = C(M8), con C el centrado, están en la misma capa;
- la otra capa son sus imágenes por el binario 2 y por 2C: M1 = 2(M3), M5 = 2C(M3),
  M2 = 2C(M8) y M6 = 2(M8);
- de las cuatro asignaciones posibles de 1, 2, 5 y 6, es la única que reproduce la
  Tabla 3.

Los valores de [`POS_16_16_14`](scripts/transcribir_grasas.py#L137),
(0.1866, 0.7516, 0.7556) y (0.4922, 0.6257, 0.7987), salen de una búsqueda aleatoria de
60 000 pruebas con el grafo fijo. Se pidió:
- contactos q y r de 4 a 9 Å; u, v, x e y de 5 a 12 Å; s entre capas de 38 a 52 Å;
- que el corte plano reprodujera la red conexa más fuerte en el mayor número de caras.

Ninguna posición de esa familia lo consigue en (110), (313) y (317) (§7.4, punto 6).

**Definición de cada grasa.** [`GRASAS`](scripts/transcribir_grasas.py#L144): la celda,
el **marco** (la matriz que pasa los [uvw] de la Tabla 2 al marco del JSON), los centros,
la simetría, la celda primitiva, el protocolo y el origen de las posiciones.

**Construcción del JSON.**
- [`bonds_by_position`](scripts/transcribir_grasas.py#L206): cada fila de la Tabla 2 →
  {molécula de origen, posición del vecino = posición de Mj + [uvw] transformado, φ,
  etiqueta}.
- [`hkl_json`](scripts/transcribir_grasas.py#L223): los índices de la Tabla 3, del marco
  de Hollander al del JSON.
- [`json_dict`](scripts/transcribir_grasas.py#L229): el JSON completo. Incluye la Tabla 2
  y la 3 originales para trazabilidad, las caras de la figura de MONTY (sacadas de
  `referencia_figuras.csv`) y el protocolo.
- [`build_graph`](scripts/transcribir_grasas.py#L262): el grafo, construido igual que
  luego lo hará `load_graph_file`.

**Redes conexas** (búsqueda topológica, como FACELIFT):
- [`to_primitive`](scripts/transcribir_grasas.py#L273): el mismo grafo en la celda
  primitiva. Las redes conexas y la E_att de la Tabla 3 se definen por celda primitiva
  (Z_prim = 2, 4 y 4).
- [`primitive_hkl`](scripts/transcribir_grasas.py#L308): los índices en la primitiva,
  h′ = P·h. Si no son enteros, (hkl) no es un plano de la red centrada y se toma 2h.
- [`strongest_net(g, hkl)`](scripts/transcribir_grasas.py#L400): la red conexa más
  fuerte.
  - Cada subred recibe un desplazamiento entero de capa k_s. Un enlace (i → j,
    desplazamiento t) es interno a una capa si h·t + k_j − k_i = 0.
  - Con mcd(h) = 1, las asignaciones posibles se generan por un árbol: cada subred entra
    por un enlace de la capa ([`_assignments_tree`](scripts/transcribir_grasas.py#L358)).
    Con mcd = n > 1 se prueba una caja |k| ≤ max(2, n)
    ([`_assignments_box`](scripts/transcribir_grasas.py#L393)), y hay n capas por
    periodo.
  - Las asignaciones se ordenan por E_slice, de mayor a menor. La primera cuyas capas son
    redes conexas es la red conexa más fuerte.
  - Una capa es una red conexa ([`_layer_ok`](scripts/transcribir_grasas.py#L322)) si
    sus enlaces internos la conectan (búsqueda en profundidad) y los vectores de los
    ciclos tienen rango 2 e índice 1 en el retículo del plano. El índice es el mcd de los
    menores 2 × 2 de los coeficientes; el retículo del plano lo da
    [`_plane_lattice`](scripts/transcribir_grasas.py#L317).
  - Devuelve E_slice por GU y los enlaces que rompe.
- [`capa_propia`](scripts/transcribir_grasas.py#L434): la capa propia de (hkl), que es
  (hkl) o 2·(hkl). Por ejemplo, (001) de la red I de β′-10.12.10 → (002).
- [`check`](scripts/transcribir_grasas.py#L444): para las caras de la Tabla 3 y de las
  figuras de MONTY, la E_att de la red conexa más fuerte y la del mejor corte plano, con
  la convención de la Tabla 3, **Z_prim·(E_cr − E_slice)** (la energía de los enlaces
  rotos por celda primitiva). Es la convención que reproduce los números de la tabla.

**Morfología de energía de unión** (Fig. 1):
- [`equivalentes`](scripts/transcribir_grasas.py#L483): las orientaciones equivalentes
  por el grupo puntual, más las opuestas. Con enlaces de par, (hkl) y (−h−k−l) rompen los
  mismos enlaces. [`forma`](scripts/transcribir_grasas.py#L495) etiqueta la forma {hkl}.
- [`caras_candidatas`](scripts/transcribir_grasas.py#L500): las (hkl) coprimas con
  |h|, |k| ≤ 3 y |l| ≤ 5, una de cada par ±.
- [`energias_corte_plano`](scripts/transcribir_grasas.py#L512): la E_att del mejor corte
  plano de la capa propia de cada cara. Es lo más parecido al módulo de Cerius², pero
  solo con los enlaces de la Tabla 2.
- [`morfologia_energia_union`](scripts/transcribir_grasas.py#L528): el poliedro con
  R ∝ E_att.
  - Si varias capas dan la misma orientación, se queda la de menor E_att.
  - Descarta las caras que no pueden tocar el poliedro de las caras de índices ≤ 1.
  - Construye el poliedro con `analysis.wulff_faces`, que da las caras y la fracción de
    área de cada familia.

**[`main`](scripts/transcribir_grasas.py#L559).** Imprime los enlaces y la comprobación
de cada grasa. Escribe los JSON y comprueba que, leídos con `load_graph_file`, dan el
mismo grafo (Z, número de enlaces y E_cr). Escribe `comprobacion_grafos.csv`.

### 6.2 `scripts/digitalizar_monty.py`: la referencia

- [`CALIBRACION`](scripts/digitalizar_monty.py#L34) da, para cada figura: la imagen, la
  fila de píxeles de S = 1 y la de S = 0 (el marco de los ejes, las filas y columnas con
  una línea oscura en más del 60 % de la imagen), la columna de Δμ = 0 y los píxeles por
  kcal/mol (de los centros de las etiquetas de los ticks «0» y «20», «0» y «50», y «0» y
  «10»).

  | Figura | Imagen | S = 1 | S = 0 | Δμ = 0 | px por kcal/mol | kcal/mol por px |
  |---|---|---|---|---|---|---|
  | 2 (β-16.16.16) | `page_5_0.jpg` | 23 | 763 | 112.0 | 44.05 | 0.023 |
  | 3 (β′-10.12.10) | `page_5_1.jpg` | 19 | 719 | 99.0 | 15.40 | 0.065 |
  | 4 (β′-16.16.14) | `page_5_2.jpg` | 27 | 736 | 116.0 | 80.70 | 0.012 |

- [`leer_imagen`](scripts/digitalizar_monty.py#L42): la imagen en escala de grises, con
  PIL, que viene con matplotlib.
- [`cruces`](scripts/digitalizar_monty.py#L48): para la fila de un S, busca píxeles
  oscuros (gris < 120 en una banda de 3 píxeles). Agrupa las columnas contiguas (un hueco
  de más de 2 píxeles separa grupos) y pasa el centro de cada grupo a Δμ.
- [`main`](scripts/digitalizar_monty.py#L60): imprime los cruces en las filas
  [`NIVELES`](scripts/digitalizar_monty.py#L39) = S = 0.03, 0.1, 0.3, 0.5, 0.7 y 0.9, y
  dibuja la figura de control (§9.9).

Los cruces incluyen también el texto de las etiquetas de las curvas. Por eso **la
asignación a cada grupo se hizo a mano**, mirando la figura, y los valores dudosos llevan
confianza «media» y un margen `dmu_err`.

### 6.3 `scripts/run_monty.py`: los barridos

- [`build_parser`](scripts/run_monty.py#L75):
  - `--grafo`, `--phi` y `--T`;
  - `--caras`;
  - `--dmu` o `--dmu-kcal`, como lista o como «inicio fin paso» ([`rango`](scripts/run_monty.py#L47));
  - `--semillas`, `--tam`, `--equil`, `--muestreo` y `--lambdas`;
  - `--huecos-cerrados-fijos` (la regla de `KMC3D`);
  - `--procesos`, `--solo-subida LO HI` y `--salida`.
- [`main`](scripts/run_monty.py#L98):
  - con un JSON de grasa, los valores por defecto (caras, T, caja, eventos y λ) salen de
    sus campos `faces` y `protocolo`;
  - el CSV de salida es por defecto `outputs/03_validacion_monty/barridos/<grafo>.csv`;
  - **reanudable**: los puntos (cara, Δμ, semilla) que ya están en el CSV no se repiten;
  - cada resultado se añade al CSV en cuanto termina
    ([`guardar`](scripts/run_monty.py#L152)), así que un barrido interrumpido no pierde
    nada; los mapas de alturas van a `<grafo>.mapas.pkl`;
  - corre con `run_parallel("kmc3d.monty:sticking_point", ...)`, que usa `subprocess`
    porque `multiprocessing` falla en el sandbox.
- [`subida(prev, dcol, lo, hi)`](scripts/run_monty.py#L55): los puntos de cada curva
  media con lo < S < hi, más uno a cada lado. Con `--solo-subida 0.02 0.98`, las semillas
  2 y 3 solo se lanzan ahí.

---

## 7. Los datos: `data/monty2004/`

Documentados en [`data/monty2004/README.md`](data/monty2004/README.md).

### 7.1 `referencia_figuras.csv`

Una fila por **grupo de curvas**, con Δμ en kcal/mol. Las columnas son:
- `grasa`, `figura`, `T_K`, `grupo`, `caras` y `tipo` (superior, lateral o basal);
- `dmu_texto`: el umbral del texto;
- `dmu_S01`, `dmu_S05` y `dmu_S09`: los cruces digitalizados;
- `dmu_err`: el margen;
- `confianza`: alta, media o texto.

Contenido completo:

| Grasa | Grupo | Caras | Texto | S = 0.1 | S = 0.5 | S = 0.9 | Confianza |
|---|---|---|---|---|---|---|---|
| β-16.16.16 | 1 | (1-11) | 0 | 0.19 | 0.95 | 2.36 | alta |
| | 2 | (-110) (1-10) | 0 | 1.11 | 2.25 | 4.14 | alta |
| | 3 | (-111) (1-1-1) | 0 | 2.30 | 4.53 | 6.65 | alta |
| | 4 | (2-1-3) (2-1-2) | 7 | 7.92 | 9.34 | 10.72 | alta |
| | 5 | (0-10) (0-11) (010) (2-1-1) (2-10) (0-1-1) | 7 | 8.25 | 9.59 | 11.08 | alta |
| | 6 | (100) (10-1) (-101) (20-3) (30-5) | 13 | 14.5 | 15.8 | 17.2 | alta |
| | 7 | (001) | 60 | | | | texto |
| β′-10.12.10 | 1 | (011) (013) (110) (112) (310) (610) (611) | 0 | 0.20 | 0.35 | 1.43 | media |
| | 2 | (211) | 2 | 3.73 | 4.97 | 6.27 | alta |
| | 3 | (101) (200) (201) | 12 | 13.34 | 14.64 | 15.94 | alta |
| | 4 | (002) | 43 | 44.64 | 46.07 | 47.69 | alta |
| β′-16.16.14 | 1 | (020) (0-21) (0-22) (0-11) | 0 | 0.14 | 0.54 | 1.56 | alta |
| | 2 | (310) (313) (314) (315) (316) (317) | | 1.60 | 2.20 | 2.86 | media |
| | 3 | (111) (112) (113) (1-14) | | 2.17 | 3.17 | 4.45 | media |
| | 4 | (110) (11-1) | | 3.59 | 4.46 | 5.72 | media |
| | 5 | (205) (204) | | 4.52 | 5.57 | 7.20 | media |
| | 6 | (203) | | 4.98 | 5.86 | 7.26 | media |
| | 7 | (100) (202) (201) (30-1) | | 5.55 | 6.90 | 8.00 | media |
| | 8 | (001) | 62 | | | | texto |

Las basales de las Figs. 2 y 4 están fuera del eje, así que solo tienen el umbral del
texto. La (002) de la Fig. 3 sí tiene curva, pero en la comparación de S = 0.1 se usa el
texto (43).

### 7.2 Los JSON de las grasas

`beta_16_16_16.json`, `betap_10_12_10.json` y `betap_16_16_14.json` tienen:
- `name`, `fuente` y `units` (kcal/mol);
- `cell` y `ajuste` (el marco);
- `posiciones` (de dónde salen) y `centers`;
- `symops`;
- `bonds_by_position`, una fila por enlace de la Tabla 2;
- `tabla2_hollander` y `tabla3_hollander`, las tablas originales con los índices en los
  dos marcos;
- `celda_primitiva`;
- `faces`, las caras de la figura de MONTY;
- `protocolo` y `notes`.

Resultado de cargarlos:

| Grasa | Z | Enlaces de la Tabla 2 | Enlaces por celda | E_cr (kcal/mol por GU) |
|---|---|---|---|---|
| β-16.16.16 | 2 | 7 | 8 | 88.25 |
| β′-10.12.10 | 8 | 4 | 32 | 63.30 |
| β′-16.16.14 | 8 | 12 | 48 | 91.61 |

Longitudes de los enlaces, que sirven para comprobar que son contactos razonables:
- β-16.16.16: p 5.40 Å; q1 10.12, q2 7.15, r1 11.04 y r2 9.87; s1 50.00 y s2 49.16;
- β′-10.12.10: p 5.70; q 7.08 y r 6.83; s 24.97;
- β′-16.16.14: p_A y p_B 7.50; q1 8.98, q2 6.20, r1 6.69 y r2 5.54; u, v, x e y 9.06;
  s_A 45.91 y s_B 38.12.

### 7.3 `comprobacion_grafos.csv`

Una fila por cara (83, contando las de la Tabla 3 y las de las figuras). Columnas:
- `origen`: tabla3 o fig_monty;
- `hkl` (marco del JSON), `hkl_hollander` y `cara_tabla3`;
- `hkl_primitiva`;
- `E_att_tabla3` y `redes_tabla3`;
- `E_att_red_conexa` y `E_att_corte_plano`;
- `dif_red_pct`;
- `enlaces_rotos_red`.

Resumen frente a la Tabla 3:

| Grasa | Caras | Diferencia de la red conexa más fuerte |
|---|---|---|
| β′-10.12.10 | 5 | entre −1.8 % y +2.9 % |
| β′-16.16.14 | 13 | 12 dentro del 0.4 %; la (112), −23.1 % (errata, punto 3) |
| β-16.16.16 | 10 | entre +0.2 % y +2.9 % (la Tabla 3 se calculó con otras energías, punto 2) |

### 7.4 Discrepancias del artículo de Hollander y cómo se resolvieron

1. **Marco de β-16.16.16.** La Tabla 1 da α = 74.5°, β = 121.7° y γ = 124.3°, pero las
   Tablas 2 y 3 están en la celda con **a invertido** (β = 58.3°, γ = 55.7°). Solo en
   esa celda, las caras de MONTY con red conexa (los grupos 5 a 7 de la Fig. 2) son las
   de la Tabla 3. El JSON usa la celda (a, −b, −c) de la de las Tablas 2 y 3, que tiene la
   métrica de la Tabla 1, es dextrógira y se diferencia de la Tabla 1 en una inversión,
   que es simetría de P-1. Así, los índices del JSON son los de MONTY. Cambio:
   [uvw] → [u, −v, −w] y (hkl) → (h, −k, −l).
2. **E_att de la Tabla 3 de β-16.16.16.** Las 10 caras quedan entre 0.1 y 3.4 kcal/mol por
   debajo de lo que da la Tabla 2. Con p = 31.35 y r2 = 28.3 (en vez de 32.6 y 29.1),
   coinciden todas dentro de ±0.1. La Tabla 3 se calculó con otras energías, quizá las de
   la ref. 16. **El JSON usa la Tabla 2** (ver la sensibilidad en §12.3).
3. **(112) de β′-16.16.14.** La Tabla 3 le da 254.75, el mismo valor que a (110). El grafo
   le da 196.03, la misma red que (111) y (113), que tienen 196.17 en la tabla. La Fig. 4
   de MONTY pone (112) en el grupo de (111) y (113), así que lo más probable es una
   **errata** de la tabla.
4. **Etiquetado de β′-10.12.10.** Dos asignaciones de M1, M2, M6 y M7 reproducen la
   Tabla 3 por igual (el enlace s a 25.0 o a 29.2 Å). Se usa la de 25.0 Å, la única que
   da a (1-12) y (2-11) la misma red conexa, como dice Hollander en el §4.3.
5. **Redes conexas que la Tabla 3 no lista.**
   - β′-10.12.10: el grafo, con cualquiera de los dos etiquetados, tiene redes conexas en
     (011), (110) y (310), con E_att de 179 a 195. La tabla solo da (1-12) y (2-11) como
     superiores.
   - β-16.16.16: MONTY llama «no conexas» a sus grupos 1 a 3, que son las formas T1 de la
     Tabla 3. Solo son conexas a través de los enlaces s, que son débiles.
6. **Corte inicial de β′-16.16.14.** Con las posiciones reconstruidas, el mejor corte
   plano no es la red conexa más fuerte en (110), (313) y (317). Por ejemplo, en (110) el
   corte plano da 199.10 y la red, 254.73. En esas caras, la superficie inicial de
   `SlabKMC` no es la capa F, y la relaja el equilibrado.
7. **Índices que no son planos de la red centrada.** En β′-16.16.14, (100), (201), (203),
   (205) y (30-1) tienen h + k impar; en β′-10.12.10, (201) y (610) tienen h + k + l
   impar. `SlabKMC` simula la orientación con la celda convencional, y la capa propia es
   la de 2h. Las caras con índices no coprimos, como (020), (0-22), (202), (204) y (002),
   se simulan con los índices reducidos: (0-22) y (0-11) son la misma simulación.

---

## 8. Los tests

26 tests nuevos, de 100 en total. Al escribir este documento se volvieron a correr los
26: pasan en unos 11 s.

**`tests/test_basis_graph.py`** (8 tests):
- [`TestFromCrystalGraph`](tests/test_basis_graph.py#L30):
  - un `CrystalGraph` convertido da la misma E_cr, la misma energía total y la misma
    tabla de caras (E_att, E_slice y d_hkl) en todas las caras coprimas de índices ≤ 2,
    para Kossel, β-hematina y un cúbico anisótropo;
  - se rechazan los enlaces repetidos, los de energía no positiva y los de una GU consigo
    misma.
- [`TestSupercell`](tests/test_basis_graph.py#L54): la supercelda 2 × 1 × 3 de β-hematina
  tiene 6 GU, 6 veces los enlaces, la misma E_cr, las mismas longitudes de enlace y, para
  cada cara, la misma E_att, E_slice y d.
- [`TestFromCenters`](tests/test_basis_graph.py#L78):
  - un P-1 con una molécula independiente da Z = 2, y los enlaces entre moléculas
    relacionadas por un centro de inversión no se duplican;
  - un vecino que no existe da error.
- [`TestUnitsAndIO`](tests/test_basis_graph.py#L104): la conversión entre kcal/mol y kT
  ida y vuelta, y el JSON ida y vuelta.
- [`TestSliceCell`](tests/test_basis_graph.py#L124): para todas las caras coprimas de
  índices ≤ 3 y algunas más altas en la celda de β-hematina, det = 1, h·u = h·v = 0 y
  h·w = 1, con u y v reducidas según Lagrange-Gauss.

**`tests/test_slab.py`** (13 tests):
- [`TestMontyRates`](tests/test_slab.py#L59):
  - [`test_equals_split_rates`](tests/test_slab.py#L60): tasas iguales a las de
    `SplitRates` código a código, con cuatro pares de λ;
  - [`test_detailed_balance_and_limits`](tests/test_slab.py#L71): ln(k+/k−) = Δμ + x, la
    unión uniforme de Gilmer y que se rechazan las λ fuera de rango.
- [`TestSlabState`](tests/test_slab.py#L83):
  - [`test_incremental_matches_rebuild`](tests/test_slab.py#L84): `validate()` tras
    varios tramos, en Kossel (001) y (111), β-hematina (100) y (2-1-3), una supercelda y
    con `allow_enclosed=False`;
  - [`test_codes_match_brute_force`](tests/test_slab.py#L103): la energía de cada sitio
    coincide con la contada «a mano» a partir de los vectores cartesianos de los enlaces,
    sin usar las tablas del motor (helper
    [`brute_force_energies`](tests/test_slab.py#L34)), en superceldas con base > 1.
    Comprueba la transformación a la celda de capa y los códigos de bits;
  - [`test_growth_and_etching_expand_box`](tests/test_slab.py#L117): la caja crece por
    arriba al crecer y por abajo al disolverse;
  - [`test_determinism_and_pickle`](tests/test_slab.py#L130): la misma semilla da la misma
    trayectoria, otra semilla da otra, y el pickle conserva el estado;
  - [`test_checks`](tests/test_slab.py#L152): se rechazan un grafo en kcal/mol y una caja
    demasiado pequeña.
- [`TestSlabPhysics`](tests/test_slab.py#L166):
  - [`test_flat_vs_rough_faces`](tests/test_slab.py#L167): en Kossel con φ = 4 y Δμ = 1,
    S(001) < 0.1 y S(111) > 0.4;
  - [`test_equilibrium`](tests/test_slab.py#L179): |S| < 0.03 a Δμ = 0;
  - [`test_particle_hole_symmetry`](tests/test_slab.py#L187): (N_g/N_e)(+Δμ)·(N_g/N_e)(−Δμ)
    = 1 ± 0.05, y el cociente vale ≈ 2.5, así que la prueba no es trivial;
  - [`test_sticking_point_and_onsets`](tests/test_slab.py#L199): `sticking_point` con Δμ
    en kT y en kcal/mol, y `crossing` sobre curvas sintéticas;
  - [`test_compare_with_reference`](tests/test_slab.py#L213): unos escalones sintéticos
    centrados en la referencia de β′-10.12.10 cumplen todos y salen en el mismo orden;
  - [`test_rounding_with_strong_bonds`](tests/test_slab.py#L228): β-16.16.16, (0-10),
    8 kcal/mol, 40 × 40 y 50 000 eventos. Mide el error relativo del total del Fenwick
    justo antes de cada elección y exige que quede por debajo de 10⁻⁹.

**`tests/test_grasas.py`** ([`TestGrasas`](tests/test_grasas.py#L18), 5 tests):
- [`test_json_al_dia`](tests/test_grasas.py#L19): los JSON del disco son los que genera
  el script.
- [`test_grafos`](tests/test_grasas.py#L26): Z, número de enlaces y E_cr; las caras de
  cada JSON son las de la referencia.
- [`test_tabla3`](tests/test_grasas.py#L40): la red conexa más fuerte reproduce la
  Tabla 3 dentro del ±3 %, con la excepción documentada de (112).
- [`test_morfologia_energia_union`](tests/test_grasas.py#L55): las formas que deben salir
  en la morfología de corte plano, y que la basal domine (> 80 % del área).
- [`test_solo_subida`](tests/test_grasas.py#L76): la zona de subida que selecciona
  `run_monty.subida`.

---

## 9. El notebook 03, sección por sección

`notebooks/03_validacion_monty.ipynb`. Tiene dos partes: A, metodología, sin datos de
grasas, con energías y Δμ en kT y tiempo en 1/k0; y B, las grasas, con Δμ en kcal/mol
como en el artículo. Salvo que se diga otra cosa, todas las corridas usan las reglas STS
de MONTY (`allow_enclosed=True`).

### 9.1 Configuración (§1 del notebook)

- La raíz del repositorio se busca subiendo desde el directorio actual hasta encontrar
  `kmc3d/`. `scripts/` se añade a `sys.path` para importar `transcribir_grasas` y
  `digitalizar_monty`.
- Hay tres funciones auxiliares:
  - `guardar(fig, nombre)` escribe `outputs/03_validacion_monty/<nombre>.png` a 150 dpi
    si `GUARDAR = True`;
  - `en_cache(nombre, calcular)` devuelve `cache/<nombre>.pkl` si existe y, si no, lo
    calcula y lo guarda (para recalcular, se borra el archivo);
  - `barrido(nombre, tareas)` corre una lista de tareas de `sticking_point` con
    `run_parallel`, con caché.
- Colores y marcadores fijos: `render.FACE_PALETTE` y `viz.MARKERS`.
- Con las cachés, el notebook entero se ejecuta en 0.2 minutos.

### 9.2 §2.1: correspondencia de tasas

**Qué se hace.** Se compara `MontyRates(λ1, λ2)` con `SplitRates(1 − λ2, λ1)` en
**todos** los códigos de vecindad del grafo de β-hematina de prueba (2187 = 3⁷ códigos),
con Δμ = 1.3 y cuatro pares de λ: (½, ½), (0, 0), (1, 0) y (0.3, 0.8). También se
comprueba el balance detallado.

**Resultado.**
- Error relativo máximo en k+ y en k−: **0.0** exacto en los cuatro casos.
- Error del balance: de 1.1·10⁻¹⁶ a 8.9·10⁻¹⁶, el redondeo.

El notebook incluye también la tabla de correspondencia completa entre MONTY y `kmc3d`
(§3.1 de este documento).

### 9.3 §2.2: equilibrio, S(Δμ = 0) → 0

**Qué se espera.** A Δμ = 0 la superficie no crece ni se disuelve en promedio, así que
S = (N_g − N_e)/N_g → 0 al crecer el número de eventos N. La forma de acercarse depende
de la cara:
- en una cara **lisa**, N_g − N_e es la fluctuación del número de adátomos, que está
  acotada, y S ∝ 1/N;
- en una cara **rugosa**, la altura media hace un paseo aleatorio, N_g − N_e ∝ √N y
  S ∝ 1/√N.

**Qué se hace.** Kossel con φ = 3 kT (las caras {100} son lisas a esa φ), caja de
40 × 40, 5·10⁴ eventos de equilibrado y N = 10⁴, 3·10⁴, 10⁵ y 3·10⁵ de muestreo. 10
semillas por punto, en (001), (011) y (111). Caché: `equilibrio.pkl`.

**Resultado.** La raíz cuadrática media de S entre semillas:

| N | (001) | (011) | (111) |
|---|---|---|---|
| 10⁴ | 8.5·10⁻⁴ | 0.019 | 0.014 |
| 3·10⁴ | 3.2·10⁻⁴ | 0.009 | 0.009 |
| 10⁵ | 9.6·10⁻⁵ | 0.006 | 0.006 |
| 3·10⁵ | 4.5·10⁻⁵ | 0.003 | 0.004 |

![equilibrio](outputs/03_validacion_monty/equilibrio_S_vs_N.png)

**La figura** `equilibrio_S_vs_N.png`:
- en ejes logarítmicos, la rms de S entre semillas frente al número de eventos de
  muestreo;
- la línea discontinua (∝ N^−1/2) y la punteada (∝ N^−1) pasan por el primer punto de las
  caras rugosas (su media) y de la lisa;
- la (001) baja dos órdenes de magnitud más que las rugosas y sigue la recta 1/N (entre
  los extremos, la pendiente es −0.87);
- (011) y (111) siguen la recta 1/√N.

Es lo que se espera de una cara lisa y de dos rugosas.

### 9.4 §2.3: simetría partícula-hueco

**El argumento.** Con λ1 = λ2 = ½, y si todas las subredes tienen la misma energía total
E_full = 2·E_cr (se cumple siempre que todas las GU sean equivalentes por simetría), el
cambio n → 1 − n (ocupado ↔ vacío) transforma:
- la energía de enlace de un sitio, E → E_full − E, así que x → −x;
- una unión a Δμ en un despegue a −Δμ con la misma tasa:
  e^{(Δμ + x)/2} = e^{−(−Δμ)/2 − (−x)/2};
- las dos reglas STS de MONTY una en otra: «no se une una GU sin ningún enlace» ↔ «no se
  despega una GU con todos los enlaces»;
- el cristal, que estaba debajo de la superficie (hkl), en algo que está encima: es la
  cara (−h−k−l).

Por tanto, crecer (hkl) a +Δμ es la misma dinámica (en distribución, evento a evento) que
disolver (−h−k−l) a −Δμ: **R_(hkl)(Δμ) = −R_(−h−k−l)(−Δμ)**, con N_g y N_e
intercambiados. Es lo que quiere decir MONTY con «para mantener el equilibrio en Δμ = 0,
también se prohíbe despegar una GU totalmente enlazada».

Consecuencias:
- Es una **prueba exacta de todo el motor**: tasas, reglas, códigos, contorno periódico,
  y la caja que crece por arriba al crecer y por abajo al disolverse.
- La regla de `KMC3D` (`allow_enclosed=False`) **no tiene pareja**: su imagen sería «una
  GU sin enlaces no se despega». Por eso rompe la simetría.
- Gilmer (λ = 0) tampoco es simétrico: la unión no depende del sitio y el despegue sí.

**Qué se hace.** Dos sistemas, tres reglas, Δμ positivos y negativos:
- **Kossel con φ = 3.** (001) y (111) son centrosimétricas, así que su opuesta es la misma
  cara. Caja de 40 × 40, 5·10⁴ + 1.5·10⁵ eventos, Δμ = ±0.5, ±1, ±1.5, ±2 y ±3, y 6
  semillas. Se prueban las tres reglas: MONTY, «huecos cerrados no se llenan» y Gilmer.
- **Un cristal P1 polar de juguete**, sin inversión:
  - celda triclínica de 10, 11 y 12 Å, con ángulos de 95°, 100° y 85°;
  - dos GU distintas, A en el origen y B en (0.05, 0.1, 0.3);
  - A–B fuerte dentro de la celda (3.5 kT) y B–A′ débil hacia la celda de arriba (1.0);
  - laterales de A isótropos (2 + 2) y de B anisótropos (3.5 + 0.5);
  - las dos subredes suman lo mismo, E_full = 12.5 kT, con E_cr = 6.25.

  Caras (001) y (00-1), caja de 30 × 30, 6·10⁴ + 2·10⁵ eventos, Δμ = ±0.5, ±1, ±2 y ±3,
  y 8 semillas. Se prueban las reglas de MONTY y «huecos cerrados no se llenan».

Caché: `particula_hueco.pkl`.

**Resultado** (el cociente R(+Δμ)/[−R_opuesta(−Δμ)] y z = diferencia/error combinado):

| Caso | Regla | Puntos | max \|z\| | Mayor desviación del cociente |
|---|---|---|---|---|
| Kossel | MONTY | 10 | 3.67 | 1.22 (en Δμ = 0.5; ver abajo) |
| Kossel | huecos cerrados no se llenan | 10 | 2.72 | 0.36 |
| Kossel | Gilmer | 10 | 469.6 | 247 |
| P1 polar | MONTY | 8 | **0.99** | 0.42 |
| P1 polar | huecos cerrados no se llenan | 8 | **11.9** | 0.34 |

- **Kossel con las reglas de MONTY.**
  - Para Δμ ≥ 1, el cociente está entre 0.979 y 1.002: dentro del 2 % en (001) cerca de
    su umbral, con |z| < 1, y del 0.2 % en el resto.
  - En Δμ = 0.5, la (001) casi no crece (S ≈ 0.03, R ≈ 0.004 frente a 0.002). El
    cociente es 2.2, pero con z = 1.8 es compatible con el ruido.
  - El |z| = 3.7 es la (111) a Δμ = 3, con una diferencia de solo el 0.2 %. Con 6
    semillas, z sigue una t de Student con unos 10 grados de libertad, y la probabilidad
    de un |t| ≥ 3.7 en alguno de 20 puntos es de un 8 %.
- **P1 polar.**
  - Con las reglas de MONTY, |z| ≤ 1 en los 8 puntos.
  - Si los huecos cerrados no se llenan, la simetría se rompe: el cociente baja a 0.66–0.88
    con |z| hasta 11.9.

**El efecto de la regla en S** (solo crecimiento, Δμ > 0), diferencia entre «no se
llenan» y MONTY:
- en Kossel es despreciable: como mucho −0.015, en (001) a Δμ = 0.5;
- en el P1 polar, S baja hasta **0.14**: (00-1) a Δμ = 2 da 0.633 frente a 0.769.

Con este resultado, el autor decidió (2026-11-24) que el slab use las reglas de MONTY.

![particula_hueco](outputs/03_validacion_monty/particula_hueco.png)

**La figura** `particula_hueco.png` tiene dos paneles.
- **Arriba, Kossel con φ = 3.**
  - En escala logarítmica, R(+Δμ) del crecimiento de (hkl) (líneas: continua para (001),
    discontinua para (111)) y −R(−Δμ) de la disolución de la opuesta (símbolos huecos:
    círculos para (001), cuadrados para (111)).
  - Color por regla: azul para MONTY, naranja para «huecos cerrados no se llenan» y verde
    para Gilmer.
  - Con las dos reglas de λ = ½, los símbolos caen sobre las líneas: la disolución es la
    imagen exacta del crecimiento.
  - Con Gilmer, los símbolos verdes quedan uno o dos órdenes de magnitud por debajo de las
    líneas verdes: disolver es mucho más lento que crecer.
- **Abajo, el P1 polar.**
  - El cociente R_(hkl)(+Δμ)/[−R_(−h−k−l)(−Δμ)] frente a Δμ, en escala lineal, con barras
    de error.
  - Azul (MONTY): pegado a 1 desde Δμ = 1. En Δμ = 0.5 sale 1.42 con una barra que llega
    a 1.84, es decir, ruido.
  - Naranja (sin llenar huecos): por debajo de 1 (0.66–0.98), y solo se acerca a 1 a Δμ
    alto.

### 9.5 §2.4: Kossel, curvas S(Δμ) por cara

**Qué se espera** (Hartman-Perdok y lo que dice MONTY de sus grasas):
- (001) es una cara F: tiene un umbral de nucleación 2D que sube con φ;
- (011) es S y (111) es K: crecen desde Δμ = 0.

Referencia para las rugosas: si todas las uniones y despegues fueran en kinks (x = 0),
k−/k+ = e^{−Δμ} y S = 1 − e^{−Δμ}, con S = ½ en ln 2 ≈ 0.69. Los adátomos que llegan y se
van suman a N_g y a N_e por igual y bajan S, así que las rugosas deben quedar algo por
debajo de esa curva.

**Qué se hace.** El protocolo de MONTY para β-16.16.16: 40 × 40, 10⁵ + 10⁵ eventos y
λ = ½. φ = 2, 3, 4 y 5 kT; caras (001), (011) y (111); Δμ de 0 a 8 en pasos de 0.25; 3
semillas, en total 1188 corridas. Caché: `kossel_curvas.pkl`.

**Resultado** (Δμ en kT en que la curva media cruza cada nivel):

| φ | Cara | S = 0.1 | S = 0.5 | S = 0.9 |
|---|---|---|---|---|
| 2 | (001) | 0.243 | 0.952 | 2.579 |
| | (011) | 0.127 | 0.783 | 2.492 |
| | (111) | 0.122 | 0.749 | 2.456 |
| 3 | (001) | 0.652 | 1.426 | 3.122 |
| | (011) | 0.135 | 0.829 | 2.647 |
| | (111) | 0.120 | 0.747 | 2.489 |
| 4 | (001) | 1.199 | 1.937 | 3.823 |
| | (011) | 0.147 | 0.880 | 2.744 |
| | (111) | 0.120 | 0.743 | 2.491 |
| 5 | (001) | 1.852 | 2.583 | 4.558 |
| | (011) | 0.161 | 0.942 | 2.808 |
| | (111) | 0.116 | 0.737 | 2.458 |

- El umbral de (001) sube con φ: Δμ(S = 0.1) = 0.24, 0.65, 1.20 y 1.85.
- (111), la cara K, llega a S = ½ en 0.74–0.75 para todos los φ, cerca de ln 2.
- (011), la cara S, se aleja del límite de kinks al subir φ (de 0.78 a 0.94): con menos
  kinks, una parte mayor de las uniones son de adátomos que vuelven a irse.

![kossel_S_vs_dmu](outputs/03_validacion_monty/kossel_S_vs_dmu.png)

**La figura** `kossel_S_vs_dmu.png`:
- cuatro paneles, uno por φ, con S frente a Δμ/kT de 0 a 8;
- azul (001), naranja (011) y verde (111), con barras de error típico entre las 3
  semillas;
- la línea gris discontinua es el límite de kinks, 1 − e^{−Δμ};
- la curva de (001) se desplaza a la derecha al subir φ y es cada vez más abrupta (la
  forma de S de MONTY);
- (011) y (111) casi no cambian y siguen por debajo de la línea gris.

**Mapas de alturas.** Kossel con φ = 4, cara (001), 40 × 40, semilla 1, a Δμ = 1, 1.75 y
4: por debajo, cerca y por encima del umbral. Caché: `kossel_mapas.pkl`.

![kossel_mapas_001](outputs/03_validacion_monty/kossel_mapas_001.png)

**La figura** `kossel_mapas_001.png`: tres mapas del final del muestreo, con la altura en
capas.
- **Δμ = 1, S = 0.03, W = 0.00**: la superficie está plana. Los adátomos llegan y se van
  sin formar núcleos estables, y el mapa es de un solo color.
- **Δμ = 1.75, S = 0.39, W = 0.18**: unas pocas islas de una capa de altura. Hay
  nucleación 2D, pero rara.
- **Δμ = 4, S = 0.91, W = 0.54**: hay alturas de 0 a 3 capas y muchas islas sobre islas:
  el crecimiento es rugoso.

**Energía de borde (semicuantitativo).** MONTY dice que el umbral lo fija la energía
libre de borde γ de la nucleación 2D.
- En la (001) de Kossel, la capa superior es un gas de red 2D cuadrado con interacción
  φ, es decir, un Ising 2D con J = φ/4. Su energía libre de borde según un eje es exacta
  (Onsager): **γ/kT = φ/2 + ln tanh(φ/4)**.
- Con una isla cuadrada, la barrera de nucleación es ΔG* = 4γ²/Δμ, y de ln R frente a
  1/Δμ sale un γ efectivo. Hay dos regímenes posibles:
  - **mononuclear** (una sola isla completa la capa): ln R ≈ cte − 4γ²/Δμ, así que
    γ = √(−pendiente/4);
  - **birth-and-spread** (muchas islas por capa):
    ln R ≈ cte + (5/6)·ln Δμ − 4γ²/(3Δμ), así que γ = √(−3·pendiente/4), ajustando
    ln(R/Δμ^{5/6}).
- En 40 × 40 y cerca del umbral no está claro cuál domina, así que se dan las dos.

Corridas: φ = 3, 4 y 5, con Δμ en ventanas alrededor del umbral (0.4–1.8, 0.8–2.6 y
1.4–3.6, en pasos de 0.2), 3·10⁵ eventos de muestreo y 2 semillas. Se ajustan los puntos
con 0.003 < S < 0.35. Caché: `kossel_gamma.pkl`.

| φ | Puntos | γ de Onsager | γ_eff mononuclear | γ_eff birth-and-spread | ¿Onsager entre los dos? |
|---|---|---|---|---|---|
| 3 | 3 | 1.046 | 0.788 | 1.179 | sí |
| 4 | 4 | 1.728 | 1.532 | 2.503 | sí |
| 5 | 4 | 2.335 | 2.300 | 3.835 | sí |

El valor exacto queda entre las dos estimaciones en los tres casos, y se acerca a la
mononuclear al subir φ (la nucleación es más rara). Con φ = 5 coincide al 1.5 %.

![kossel_lnR](outputs/03_validacion_monty/kossel_lnR_vs_inv_dmu.png)

**La figura** `kossel_lnR_vs_inv_dmu.png`: R(001) en escala logarítmica frente a 1/Δμ,
para φ = 3 (azul), 4 (naranja) y 5 (verde). Las rectas que se ven son la caída
exponencial ln R ∝ −γ²/Δμ: es más empinada (γ mayor) y está más a la izquierda (umbral
más alto) cuanto mayor es φ. Con φ = 5, R cae de 10⁻¹ a 10⁻⁷ en un intervalo estrecho de
1/Δμ.

### 9.6 §2.5: superficie frente a cristal finito

**Qué se hace.** La velocidad de la cara (001) en el slab (ec. 20) debe coincidir con la
de las caras {100} de un cristal finito de `KMC3D`.
- **Cristal finito:** `experiments.kossel_face_growth`, un cubo semilla de 20³ que crece
  hasta duplicar su número de GU. Se mide el plano medio del centro de cada cara.
- **Slab:** 40 × 40, 5·10⁴ + 1.5·10⁵ eventos. Usa aquí **la regla de `KMC3D`**
  (`allow_enclosed=False`) para comparar igual con igual.
- **Casos:** (φ, Δμ) = (2, 0.5), (2, 1), (2, 2), (3, 1.5) y (3, 3), con tasas de Gilmer y
  con simétricas; 3 semillas.

Cachés: `cristal_finito.pkl` y `slab_vs_cristal.pkl`.

**Resultado:**

| Tasas | φ | Δμ | R cristal | R slab | S slab | cristal/slab |
|---|---|---|---|---|---|---|
| Gilmer | 2 | 0.5 | 0.139 | 0.170 | 0.098 | 0.82 ± 0.07 |
| | 2 | 1.0 | 0.751 | 0.791 | 0.250 | 0.95 ± 0.06 |
| | 2 | 2.0 | 7.035 | 8.196 | 0.545 | 0.86 ± 0.04 |
| | 3 | 1.5 | 0.561 | 0.608 | 0.133 | 0.92 ± 0.08 |
| | 3 | 3.0 | 11.725 | 12.133 | 0.467 | 0.97 ± 0.01 |
| simétricas | 2 | 0.5 | 0.108 | 0.125 | 0.244 | 0.86 ± 0.09 |
| | 2 | 1.0 | 0.353 | 0.379 | 0.506 | 0.93 ± 0.02 |
| | 2 | 2.0 | 1.147 | 1.193 | 0.798 | 0.96 ± 0.03 |
| | 3 | 1.5 | 0.164 | 0.188 | 0.536 | 0.87 ± 0.07 |
| | 3 | 3.0 | 1.011 | 1.075 | 0.887 | 0.94 ± 0.03 |

El cristal finito crece entre un 3 % y un 18 % más despacio. Se esperaba una diferencia
de este signo: el cristal finito tiene aristas y tamaño finito (Gibbs-Thomson), que
rebajan la fuerza impulsora efectiva, sobre todo a Δμ bajo.

![slab_vs_cristal_finito](outputs/03_validacion_monty/slab_vs_cristal_finito.png)

**La figura** `slab_vs_cristal_finito.png`: el cociente R cristal / R slab frente al S del
slab, con barras de error, en azul para Gilmer y naranja para las simétricas. Todos los
puntos quedan entre 0.82 y 0.97, por debajo de la línea en 1, sin una tendencia clara con
S.

**¿Es tamaño finito?** Se repite el cristal finito con semillas de lado L = 12, 20, 32 y
48 (6 semillas) en los dos casos de cociente más bajo: Gilmer (2, 0.5) y simétricas
(3, 1.5). Caché: `cristal_finito_L.pkl`, guardada sin las coordenadas finales para que
ocupe poco.

| L | Gilmer (2, 0.5) | Simétricas (3, 1.5) |
|---|---|---|
| 12 | 0.647 ± 0.049 | 0.782 ± 0.049 |
| 20 | 0.849 ± 0.030 | 0.882 ± 0.029 |
| 32 | 0.947 ± 0.019 | 0.945 ± 0.025 |
| 48 | **0.992 ± 0.019** | **0.981 ± 0.025** |

El cociente tiende a 1: la diferencia es de tamaño finito. No se extrapola: con S ≈
0.1–0.5, la cara crece por nucleación 2D, que en una cara pequeña depende del área y de
las aristas, así que R(L) no tiene por qué ser lineal en 1/L. De hecho, un ajuste lineal
se pasa del valor del slab.

![cristal_finito_vs_L](outputs/03_validacion_monty/cristal_finito_vs_L.png)

**La figura** `cristal_finito_vs_L.png`: dos paneles, uno por caso. Cada uno muestra
R(001) del cristal finito frente a 1/L (puntos con error típico, unidos), y el valor del
slab como un cuadrado negro en 1/L = 0. Los puntos suben hacia el cuadrado al crecer L,
con curvatura.

### 9.7 §2.6: invariancia de supercelda (base > 1)

**La idea.** Las grasas necesitan varias GU por celda. Para probar el código de base > 1
sin datos externos, se describe **el mismo** cristal con una celda mayor, con 2 GU en vez
de 1: las curvas S(Δμ) no deben cambiar. Los tests ya comprueban que la energía de cada
sitio es exacta. Aquí se comprueba la estadística completa.

**Qué se hace.**
- Kossel con φ = 4, caras (001) y (111), supercelda 2 × 1 × 1;
- β-hematina de prueba, caras (100) y (011), supercelda 1 × 2 × 1.

En la supercelda, la cara (hkl) tiene índices (h·n1, k·n2, l·n3). La caja se elige con el
mismo número de GU por capa (1600) y lo más cuadrada posible en Å
(`caja_equivalente`). 5·10⁴ + 10⁵ eventos, Δμ de 0 a 4 en pasos de 0.25, 3 semillas.
Caché: `supercelda.pkl`.

**Resultado** (Δμ en kT):

| Caso | Cara | Descripción | Z | Caja | S = 0.1 | S = 0.5 | S = 0.9 |
|---|---|---|---|---|---|---|---|
| Kossel | (001) | base 1 | 1 | 40 × 40 | 1.223 | 1.932 | 3.830 |
| | (001) | supercelda 2 × 1 × 1 | 2 | 40 × 20 | 1.313 | 1.953 | 3.821 |
| | (111) | base 1 | 1 | 40 × 40 | 0.115 | 0.735 | 2.484 |
| | (111) | supercelda | 2 | 37 × 22 | 0.118 | 0.743 | 2.495 |
| β-hematina | (100) | base 1 | 1 | 54 × 30 | 0.523 | 1.279 | 2.975 |
| | (100) | supercelda 1 × 2 × 1 | 2 | 54 × 15 | 0.552 | 1.271 | 2.987 |
| | (011) | base 1 | 1 | 47 × 34 | 0.130 | 0.798 | 2.616 |
| | (011) | supercelda | 2 | 47 × 17 | 0.128 | 0.790 | 2.622 |

En S = ½ coinciden dentro del 1.1 %, y en S = 0.9, del 0.5 %. En S = 0.1, la (001) de
Kossel difiere un 7 % y la (100) de β-hematina un 6 %. Es la zona del umbral, donde S
sube despacio y el cruce es sensible al ruido; con 3 semillas no es significativo.

![supercelda](outputs/03_validacion_monty/supercelda.png)

**La figura** `supercelda.png`: dos paneles (Kossel y β-hematina) con S frente a Δμ/kT.
El color es la cara; la línea continua es la base 1 y la discontinua, la supercelda. Las
dos curvas de cada cara se superponen; solo se separan un poco en el arranque de (001).

### 9.8 §2.7: caras opuestas

**La idea.** En P-1, (hkl) y (−h−k−l) son de la misma forma y MONTY comprueba que sus
curvas coinciden (§3.2 del artículo). Para probarlo con base > 1 se construye un **cristal
P-1 de juguete** con `BasisGraph.from_centers`:
- la celda del P1 de §9.4;
- una GU independiente en (0.21, 0.13, 0.32) y su imagen por la inversión;
- un «dímero» de 4.5 kT entre las dos;
- traslaciones a, b y c de 2.4, 1.8 y 0.9 kT;
- dos enlaces cruzados de 1.35 y 0.75 kT.

`bond_table()` da 9 enlaces: el dímero y los cruzados una vez, y cada traslación una vez
por subred.

Como **control** se usa el P1 polar de §9.4, sin inversión. 30 × 30, 3·10⁴ + 10⁵ eventos,
Δμ de 0 a 6 en pasos de 0.25, 3 semillas, reglas de MONTY. Caché:
`caras_opuestas_monty.pkl`.

**Lo que cabe esperar del control.** Con enlaces de par, (hkl) y (−h−k−l) rompen los
mismos enlaces (la misma E_cut). La simetría partícula-hueco hace iguales sus energías
libres de superficie y de borde en la coexistencia. Por eso, incluso en un cristal polar,
las curvas solo pueden separarse por la cinética a Δμ finito, no en el umbral.

**Resultado** (diferencia relativa Δμ(−h−k−l)/Δμ(hkl) − 1):

| Cristal | Par | S = 0.1 | S = 0.5 | S = 0.9 |
|---|---|---|---|---|
| P-1 | (001)/(00-1) | −8.1 % | +0.6 % | −0.07 % |
| | (011)/(0-1-1) | −3.4 % | +0.8 % | +0.11 % |
| | (1-11)/(-11-1) | +3.2 % | +0.1 % | −0.26 % |
| | (100)/(-100) | −7.3 % | +0.1 % | −0.07 % |
| P1 polar | (001)/(00-1) | −7.6 % | **−5.4 %** | −1.7 % |
| | (011)/(0-1-1) | +3.3 % | **+2.7 %** | +1.0 % |

- En el P-1 coinciden: ≤ 0.8 % en S = ½ y ≤ 0.3 % en S = 0.9.
- En S = 0.1, las diferencias son de 3–8 % en los dos cristales. En el P-1 solo pueden
  ser ruido, porque las caras son equivalentes. Por tanto, el −7.6 % del P1 en el umbral
  no se distingue del ruido.
- En S = ½, el P1 sí se separa (5.4 % y 2.7 %, frente a ≤ 0.8 % en el P-1): es la
  separación cinética esperada.

La prueba de MONTY comprueba, por tanto, el código (la base > 1 y la celda de capa) más
que la física.

![caras_opuestas](outputs/03_validacion_monty/caras_opuestas.png)

**La figura** `caras_opuestas.png`: dos paneles con S frente a Δμ/kT. A la izquierda el
P-1 de juguete, con 4 pares; a la derecha el P1 polar, con 2 pares. Cada color es un par;
la línea continua es (hkl) y la discontinua, (−h−k−l). En el P-1, las dos líneas de cada
par se superponen. En el P1 se ve una separación pequeña de (001)/(00-1) (azul) en la
parte media de la curva.

### 9.9 §3.1: la referencia digitalizada

Se muestra `referencia_figuras.csv` (§7.1) y se dibuja encima de las figuras originales.

![referencia_digitalizada](outputs/03_validacion_monty/referencia_digitalizada.png)

**La figura** `referencia_digitalizada.png`: las Figs. 2, 3 y 4 de MONTY tal cual (en gris)
y, encima, círculos rojos en los valores de la tabla en S = 0.1, 0.5 y 0.9, con el número
de grupo junto al de S = 0.5. Sirve para comprobar a ojo que cada círculo cae sobre su haz
de curvas. En la Fig. 4, las curvas están muy juntas y las etiquetas de texto se cruzan
con ellas; por eso sus grupos tienen confianza «media».

También se dan los cocientes que el texto (§3.2.2) usa con el arranque de las curvas:
lateral : basal = 13 : 60 en β-16.16.16 y 12 : 43 en β′-10.12.10, que indican cristales
más laminares en el primero; y superior : lateral = 7 : 13 y 2 : 12, que indican agujas
mucho más alargadas en β′-10.12.10.

### 9.10 §3.2: los grafos de las grasas y la morfología de energía de unión

**Estado de los datos** (tabla inicial de la parte B):

| Grasa | Grafo | Corridas | Semillas | Puntos (cara, Δμ) | Con 3 semillas |
|---|---|---|---|---|---|
| β-16.16.16 | sí | 1179 | 1 2 3 | 759 | 210 |
| β′-10.12.10 | sí | 666 | 1 2 3 | 472 | 97 |
| β′-16.16.14 | sí | 1669 | 1 2 3 | 959 | 355 |

**Grafos.** Para cada grasa se muestran los enlaces de la Tabla 2, uno por fila (con la
longitud, ver §7.2), y la comprobación con la Tabla 3 (§7.3). Algunos ejemplos de los
enlaces que rompe la red conexa más fuerte:
- β-16.16.16: (00-1) rompe s1 y s2 (5.3); (10-1) rompe q1 y q2 (52.6); (100) rompe r1 y
  r2 (53.4).
- β′-10.12.10: (002) rompe 4 enlaces s (5.6); (101), 2 r y 2 s (35.0); (200), 4 r (64.4).
- β′-16.16.14: (001) rompe 2 s_B (2.34); (002), 2 s_A y 2 s_B (5.68).

**Morfología de energía de unión.** Con R ∝ E_att (Hartman y Bennema). Según el pie de la
Fig. 1, MONTY la calculó con el módulo de energía de unión de Cerius² (capas planas y el
campo de fuerzas completo), no con las redes conexas de la ref. 17, y por eso sus índices
no siempre son los de Hollander. Aquí se calcula de dos formas, solo con los enlaces de
la Tabla 2:
- **corte plano**: el mejor corte de cada orientación con |h|, |k| ≤ 3 y |l| ≤ 5. Es lo
  más parecido a Cerius²;
- **redes conexas**: la red conexa más fuerte de las caras de la Tabla 3 y de las
  figuras, y sus equivalentes por simetría. Es como lo hace Hollander.

Formas del poliedro: la fracción del área y, entre paréntesis, E_att en kcal/mol por celda
primitiva. Se recalcularon al escribir esto, porque la salida del notebook está cortada:

| Grasa | Fig. 1 (Cerius²) | Corte plano | Redes conexas |
|---|---|---|---|
| β-16.16.16 | (001) (-213) (-111) (20-3) (30-5) | {001} 87.5 % (5.3), {10-1} 8.4 % (52.6), {1-1-1} 2.7 % (116.0), {2-1-3} 1.1 % (123.6), {2-1-4} 0.3 % (123.6) | {001} 87.4 %, {10-1} 8.4 %, {1-1-1} 2.9 % (116.0), {2-1-1} 1.2 % (120.8) |
| β′-10.12.10 | (002) (101) (112) | {001} 83.3 % (5.6), {101} 13.9 % (35.0), {011} 1.5 % (179.2), {110} 1.3 % (179.2) | igual |
| β′-16.16.14 | (001) (110) (60-2) | {001} 97.6 % (2.3), {111} 1.4 % (196.0), {100} 1.0 % (173.9) | {001} 97.5 %, {111} 1.4 % (196.0), {203} 1.0 % (168.2) |

La forma {001} de β′-10.12.10 se calcula en su capa propia, (002).

**Comparación con la Fig. 1.** Las tres formas salen con el mismo aspecto que en la
Fig. 1: placa alargada, aguja y hexágono. Las caras coinciden en parte:
- **β-16.16.16.**
  - El corte plano da las superiores de la Fig. 1: {2-1-3} = (-213) y {1-1-1} = (-111).
  - Como laterales da {10-1} (52.6) en vez de {20-3} y {30-5}, que aquí cuestan 111.3.
    Pero {10-1} y {100} son las laterales que dan las redes conexas y las simulaciones
    (§3.2.1 de MONTY).
- **β′-10.12.10.**
  - La basal {002} y las laterales {101} coinciden.
  - Las superiores {011} y {110} tienen la misma E_att que {112} (179.2). Con los enlaces
    de la Tabla 2, las tres están degeneradas, y la geometría decide cuáles quedan.
- **β′-16.16.14.**
  - Salen {111} (196.0) en vez de {110} (199.1, a un 1.6 %).
  - Como laterales salen {100} (capa (200), 173.9) o {203} (168.2) en vez de {60-2}, que
    aquí cuesta 301.
  - La versión con redes conexas da las formas de la Tabla 3 de Hollander: {001}, {203} y
    {111}.

La Fig. 1 usa el campo de fuerzas completo, y aquí solo están los 7, 4 y 12 enlaces de
la Tabla 2. No se espera más coincidencia que esta.

![grasas_energia_union](outputs/03_validacion_monty/grasas_energia_union.png)

**La figura** `grasas_energia_union.png` tiene tres filas.
- **Arriba**: la fila superior de la Fig. 1 de MONTY, recortada de `page_4_0.jpg`.
- **En medio**: los poliedros de corte plano de las tres grasas (β-16.16.16, β′-10.12.10 y
  β′-16.16.14, de izquierda a derecha).
- **Abajo**: los poliedros de redes conexas.

Cómo están dibujados los poliedros:
- se ven a lo largo de la normal de la cara basal, con el eje b vertical, como en la
  Fig. 1;
- las caras que miran al observador están rellenas (la basal en gris claro, las
  inclinadas en gris oscuro);
- las laterales y superiores quedan casi de canto y llevan la etiqueta fuera del
  contorno; si dos etiquetas caen en el mismo sitio, se juntan;
- las caras h0l contienen b y quedan como lados verticales.

Lo que se ve: un rectángulo alargado con el «techo» inclinado en β-16.16.16, una tira
muy estrecha en β′-10.12.10 (la aguja) y un hexágono en β′-16.16.14, como en la fila de
arriba.

### 9.11 §3.3: las curvas S(Δμ) frente a MONTY

**Barridos** con `run_monty.py` y el protocolo del artículo (§3.1.7):

| Grasa | Caras | Rejilla de la semilla 1 (kcal/mol) | Corridas | CPU |
|---|---|---|---|---|
| β-16.16.16 | 19 | 0–20 en pasos de 0.5; basal, 40–80 en pasos de 2 | 1179 | 2.2 h |
| β′-10.12.10 | 12 | 0–20 en pasos de 0.5; basal, 36–56 en pasos de 1 | 666 | 8.6 h |
| β′-16.16.14 | 24 | 0–10 en pasos de 0.25; basal, 50–80 en pasos de 2 | 1669 | 27.6 h |

- La CPU es la suma de los segundos de cada corrida, con 21 000–32 000 eventos por
  segundo (mediana).
- Las semillas 2 y 3 se lanzaron con `--solo-subida 0.02 0.98`: solo los Δμ en que la
  curva media va de 0.02 a 0.98, más uno a cada lado.
- Las barras de error de las figuras son el error típico entre semillas.
- Entre semillas, Δμ(S = ½) tiene una desviación típica de 0.002–0.03 kcal/mol (mediana
  por grasa) y de 0.23 como máximo, en la basal de β′-16.16.14. Se volvió a comprobar al
  escribir esto: medianas de 0.034, 0.002 y 0.007, y máximos de 0.09 en (001), 0.13 en
  (002) y 0.23 en (001).

Cada grasa se compara con [`compare_with_reference`](kmc3d/monty.py#L283) y
[`order_agreement`](kmc3d/monty.py#L316). Las figuras tienen el mismo eje x que las de
MONTY (0–20, 0–50 y 0–10 kcal/mol), así que las basales de β-16.16.16 y de β′-16.16.14 se
comparan solo en la tabla.

#### β-16.16.16 (Fig. 2)

| Grupo | Caras | Medida | MONTY | kmc3d | Rango dentro del grupo | Diferencia |
|---|---|---|---|---|---|---|
| 1 | (1-11) | S = 0.5 | 0.95 | 0.93 | | −1.9 % |
| 2 | (-110) (1-10) | S = 0.5 | 2.25 | 2.05 | 0.01 | −8.8 % |
| 3 | (-111) (1-1-1) | S = 0.5 | 4.53 | 4.28 | 0.01 | −5.5 % |
| 4 | (2-1-3) (2-1-2) | S = 0.5 | 9.34 | 9.44 | 0.02 | +1.1 % |
| 5 | (0-10) (0-11) (010) (2-1-1) (2-10) (0-1-1) | S = 0.5 | 9.59 | 9.60 | 0.41 | +0.1 % |
| 6 | (100) (10-1) (-101) (20-3) (30-5) | S = 0.5 | 15.80 | 15.81 | 0.42 | +0.1 % |
| 7 | (001) | S = 0.1 frente al texto | 60 | 59.6 | | −0.7 % |

- Los 7 grupos cumplen y el orden es el de MONTY (100 % de los pares).
- **Caras opuestas:** (-110)/(1-10) dan 2.059/2.045; (-111)/(1-1-1), 4.277/4.288;
  (0-10)/(010), 9.634/9.604; (10-1)/(-101), 15.798/15.788. Coinciden dentro de 0.03
  kcal/mol, como en MONTY.
- La basal llega a S = ½ en 61.1 y a S = 0.9 en 63.1.
- Por cara, dentro de los grupos: en el 5, de 9.32 en (0-1-1) a 9.73 en (2-1-1) y
  (2-10); en el 6, de 15.56 en (100) a 15.98 en (30-5).

![beta_16_16_16](outputs/03_validacion_monty/beta_16_16_16_S_vs_dmu.png)

**La figura** `beta_16_16_16_S_vs_dmu.png`:
- S frente a Δμ (kcal/mol, de 0 a 20);
- cada grupo de la referencia tiene un color; las líneas son las curvas de `kmc3d` de
  cada cara del grupo (con barras de error) y los círculos huecos, los valores de MONTY
  en S = 0.1, 0.5 y 0.9;
- la leyenda da el número de grupo y sus caras;
- la basal (grupo 7) queda fuera del eje, como en la Fig. 2.

Los círculos caen sobre las líneas en los grupos 1 y 4–6. En los grupos 2 y 3, las curvas
de `kmc3d` van algo a la izquierda (crecen a Δμ menor).

#### β′-10.12.10 (Fig. 3)

| Grupo | Caras | MONTY (S = 0.5) | kmc3d | Rango | Diferencia |
|---|---|---|---|---|---|
| 1 | (011) (013) (110) (112) (310) (610) (611) | 0.35 | 0.60 | 0.25 (0.46–0.71) | +0.25 kcal/mol (+70 %) |
| 2 | (211) | 4.97 | 4.91 | | −1.2 % |
| 3 | (101) (200) (201) | 14.64 | 14.38 | 0.003 | −1.8 % |
| 4 | (002) | 46.07 | **41.41** | | **−10.1 %** |

- Los 4 grupos cumplen la tolerancia y el orden es el de MONTY.
- El grupo 1 cumple por la tolerancia absoluta de 1 kcal/mol, porque en relativo está a
  +70 %. Son caras rugosas, y en MONTY la curva sube casi en vertical (confianza
  «media»).
- La basal (002) sale un 10 % baja en S = ½. En S = 0.1 da 40.1, frente a 44.6 en la
  figura y 43 en el texto. Es la primera discrepancia (§12).

![betap_10_12_10](outputs/03_validacion_monty/betap_10_12_10_S_vs_dmu.png)

**La figura** `betap_10_12_10_S_vs_dmu.png`: igual que la anterior, con Δμ de 0 a 50.
- Los grupos 1–3 caen sobre los círculos.
- La curva de la basal (amarilla) sube entre 40 y 43 kcal/mol, mientras que los círculos
  de MONTY están en 44.6, 46.1 y 47.7: la curva entera está desplazada unos 4.5 kcal/mol
  a la izquierda.

#### β′-16.16.14 (Fig. 4)

| Grupo | Caras | MONTY (S = 0.5) | kmc3d | Rango | Diferencia |
|---|---|---|---|---|---|
| 1 | (020) (0-21) (0-22) (0-11) | 0.54 | 0.48 | 0.05 | −10.8 % |
| 2 | (310) (313) (314) (315) (316) (317) | 2.20 | 1.85 | 0.001 | −16.1 % |
| 3 | (111) (112) (113) (1-14) | 3.17 | 3.77 | **1.30** | +18.9 % |
| 4 | (110) (11-1) | 4.46 | 4.09 | 0.005 | −8.3 % |
| 5 | (205) (204) | 5.57 | 5.80 | 0.09 | +4.2 % |
| 6 | (203) | 5.86 | 6.22 | | +6.2 % |
| 7 | (100) (202) (201) (30-1) | 6.90 | 6.80 | 0.24 | −1.5 % |
| 8 | (001) | 62 (texto, S = 0.1) | 62.2 | | +0.4 % |

- Los 8 grupos cumplen y el orden es el de MONTY.
- El grupo 3 «cumple» de media, pero **está partido**: (1-14) llega a S = ½ en 2.80, y
  (111), (112) y (113) en 4.09–4.10, junto con el grupo 4 ((110) en 4.09 y (11-1) en
  4.09). Es la segunda discrepancia (§12).
- Las seis caras del grupo 2 dan la misma curva (1.846–1.847). La basal llega a S = ½ en
  63.9.

![betap_16_16_14](outputs/03_validacion_monty/betap_16_16_14_S_vs_dmu.png)

**La figura** `betap_16_16_14_S_vs_dmu.png`: igual, con Δμ de 0 a 10.
- El grupo 1 (azul) cae sobre sus círculos.
- El grupo 2 (naranja) sube de golpe en 1.3–1.5 kcal/mol, algo antes que MONTY.
- El grupo 3 (verde) no tiene una sola curva sino dos: la de (1-14), sola, entre los
  grupos 2 y 4, y la de (111), (112) y (113), que se confunde con la amarilla del
  grupo 4. Por eso el círculo verde de S = ½ (3.17) queda entre las dos.
- Los grupos 5–7 (rosa, verde oscuro y morado) caen cerca de sus círculos.

#### Cocientes de umbrales

Con S = 0.1 como arranque de las curvas, frente a los de la figura de MONTY (digitalizados)
y los del texto:

| Cociente | Texto | Figura de MONTY | kmc3d |
|---|---|---|---|
| lateral : basal, β-16.16.16 | 13 : 60 = 0.217 | 0.242 | **0.242** |
| lateral : basal, β′-10.12.10 | 12 : 43 = 0.279 | 0.299 | 0.327 |
| superior : lateral, β-16.16.16 (grupo 4) | 7 : 13 = 0.538 | 0.546 | 0.557 |
| superior : lateral, β-16.16.16 (grupo 5) | 7 : 13 = 0.538 | 0.569 | 0.568 |
| superior : lateral, β′-10.12.10 | 2 : 12 = 0.167 | 0.280 | 0.278 |

Los cocientes de `kmc3d` coinciden con los de las figuras de MONTY, salvo el lateral :
basal de β′-10.12.10, que hereda la discrepancia de (002). El texto da 2 kcal/mol para
(211), pero su propia Fig. 3 da 3.7 en S = 0.1. Con los números del texto, 2 : 12 pasaría
por delante de 13 : 60; con los de las figuras, el orden es el mismo en MONTY y en
`kmc3d`.

### 9.12 §4: conclusiones del notebook

Están resumidas en `PLAN_3DkMC.md` §11.3–11.4 y en las secciones 11 y 12 de este
documento. El notebook termina con el tiempo total de ejecución (0.2 minutos con las
cachés).

---

## 10. Catálogo de figuras, cachés y barridos

Todo está en `outputs/03_validacion_monty/` y versionado en git.

| Figura | Sección del notebook | Qué muestra |
|---|---|---|
| `equilibrio_S_vs_N.png` | §2.2 | rms de S a Δμ = 0 frente a N: 1/N en la cara lisa y 1/√N en las rugosas |
| `particula_hueco.png` | §2.3 | crecer (hkl) frente a disolver (−h−k−l); efecto de las reglas |
| `kossel_S_vs_dmu.png` | §2.4 | curvas S(Δμ) de Kossel, φ = 2–5, (001)/(011)/(111) |
| `kossel_mapas_001.png` | §2.4 | mapas de alturas de (001) por debajo, cerca y por encima del umbral |
| `kossel_lnR_vs_inv_dmu.png` | §2.4 | ln R frente a 1/Δμ en la zona de nucleación 2D |
| `slab_vs_cristal_finito.png` | §2.5 | R del cristal finito / R del slab |
| `cristal_finito_vs_L.png` | §2.5 | R del cristal finito frente a 1/L, hacia el slab |
| `supercelda.png` | §2.6 | mismo cristal con base 1 y 2: mismas curvas |
| `caras_opuestas.png` | §2.7 | (hkl) frente a (−h−k−l) en P-1 y en P1 |
| `referencia_digitalizada.png` | §3.1 | Figs. 2–4 con los valores de la referencia encima |
| `grasas_energia_union.png` | §3.2 | Fig. 1 de MONTY frente a los poliedros de corte plano y de redes conexas |
| `beta_16_16_16_S_vs_dmu.png` | §3.3 | curvas de β-16.16.16 frente a MONTY |
| `betap_10_12_10_S_vs_dmu.png` | §3.3 | curvas de β′-10.12.10 frente a MONTY |
| `betap_16_16_14_S_vs_dmu.png` | §3.3 | curvas de β′-16.16.14 frente a MONTY |

`scripts/digitalizar_monty.py` también escribe `referencia_digitalizada.png`, a 110 dpi y
con otro tamaño. La versión que hay ahora es la del notebook.

| Caché (`cache/`) | Sección | Contenido |
|---|---|---|
| `equilibrio.pkl` | §2.2 | 120 corridas (3 caras × 4 N × 10 semillas) |
| `particula_hueco.pkl` | §2.3 | Kossel (3 reglas) y P1 (2 reglas), ±Δμ |
| `kossel_curvas.pkl` | §2.4 | 1188 corridas (4 φ × 3 caras × 33 Δμ × 3 semillas) |
| `kossel_mapas.pkl` | §2.4 | 3 corridas con mapa |
| `kossel_gamma.pkl` | §2.4 | ventanas de umbral para γ |
| `cristal_finito.pkl` | §2.5 | `kossel_face_growth`, L = 20 |
| `slab_vs_cristal.pkl` | §2.5 | el slab con la regla de `KMC3D` |
| `cristal_finito_L.pkl` | §2.5 | L = 12–48, sin coordenadas |
| `supercelda.pkl` | §2.6 | base 1 y supercelda |
| `caras_opuestas_monty.pkl` | §2.7 | P-1 y P1 de juguete |

| Barrido (`barridos/`) | Contenido |
|---|---|
| `<grasa>.csv` | una fila por (cara, Δμ, semilla): parámetros, S, R, N_g, N_e, capas, W, H, Z, E_cr, segundos y eventos/s |
| `<grasa>.mapas.pkl` | mapas de alturas finales, con clave (cara, Δμ, semilla) |

Los mapas de los barridos están guardados, pero ninguna sección del notebook los
analiza.

---

## 11. Resultados frente a los criterios de aceptación

Los criterios se fijaron en `PLAN_3DkMC.md` §11.4 antes de los barridos.

| Criterio | Tipo | Resultado |
|---|---|---|
| Mismos grupos de caras | obligatorio | **no del todo**: en β′-16.16.14, (111), (112) y (113) van con (110) y no con (1-14) |
| Mismo orden de umbrales | obligatorio | sí, en las tres grasas (100 % de los pares) |
| Caras rugosas con S > ½ por debajo de unos 2 kcal/mol | obligatorio | sí |
| Basales muy por encima | obligatorio | sí: 59.6 y 62.2 en S = 0.1; la (002), 41.4 en S = ½ |
| Caras opuestas coinciden en β-16.16.16 | obligatorio | sí, dentro de 0.03 kcal/mol |
| Cocientes 13 : 60, 12 : 43, 7 : 13 y 2 : 12 en el mismo orden | obligatorio | sí, con los valores de las figuras; con los del texto, el texto se contradice con su Fig. 3 |
| Δμ(S = ½) por grupo dentro de ±20 % o ±1 kcal/mol | objetivo | los 19 grupos |

Parte A, en una línea por prueba:
- tasas exactas;
- equilibrio con S → 0 como 1/N y 1/√N;
- simetría partícula-hueco al 0.2 % en Kossel y con |z| ≤ 1 en el P1;
- Kossel según Hartman-Perdok;
- Onsager entre las dos estimaciones de γ;
- el slab es el límite del cristal finito grande;
- supercelda invariante al 1 %;
- caras opuestas iguales en P-1.

---

## 12. Lo que no cuadra y lo pendiente

### 12.1 β′-10.12.10: la basal (002), un 10 % baja

- `kmc3d` da 41.4 kcal/mol en S = ½ frente a 46.1 en MONTY. En S = 0.1 da 40.1, frente a
  44.6 en la figura y 43 en el texto.
- Las otras dos basales coinciden dentro del 1 %.
- **No es ruido**: entre semillas, Δμ(S = ½) tiene una desviación típica de 0.13
  kcal/mol.
- **No es el etiquetado** (§7.4, punto 4): solo cambia a qué GU de la capa inferior va el
  enlace s, y en (002) cada GU tiene igualmente un enlace s hacia abajo.
- Causa no resuelta.

### 12.2 β′-16.16.14: los grupos 2–4

- Entre 1 y 5 kcal/mol, MONTY dibuja **cuatro** curvas (S = ½ en 1.91, ~2.35, 3.17 y
  4.46) y `kmc3d` **tres**:
  - (310)–(317), todas iguales, en 1.85;
  - (1-14), sola, en 2.80;
  - (111), (112) y (113) en 4.09–4.10, **junto con (110) y (11-1)**, cuando MONTY las
    etiqueta con (1-14).
- Las cinco caras de la última curva están en la zona [1-10], y sus mejores cortes
  planos tienen casi la misma E_att (196–199 kcal/mol), aunque la red conexa más fuerte
  de (110) da 254.7.
- **No es ruido**: con 3 semillas, (111) y (110) quedan a 0.01 kcal/mol, y (1-14) a 1.3
  de ellas.
- La topología del grafo la fijan la Tabla 2 y la simetría (reproduce la Tabla 3), y las
  posiciones reconstruidas solo deciden el corte inicial.
- Hipótesis no comprobadas: MONTY pudo usar otras energías, como en la Tabla 3 de
  β-16.16.16, u otro grafo.

### 12.3 Sensibilidad de β-16.16.16 a las energías

Con las energías que reproducen la Tabla 3 (p = 31.35, r2 = 28.3), los grupos 1–3 se
alejan de MONTY: dan 0.80, 1.85 y 3.88, frente a 0.95, 2.25 y 4.53 en MONTY, y 0.93, 2.08
y 4.30 con la Tabla 2. Los grupos 4–6 casi no cambian. Lo más probable es que MONTY usara
las energías de la Tabla 2, que son las de los JSON.

Esta prueba no está guardada en el repositorio (ni en `outputs/` ni en `.descartables/`):
solo quedan sus números en `PLAN_3DkMC.md`, `data/monty2004/README.md` y un comentario
de `GRASAS`. Sus valores con la Tabla 2 (2.08 y 4.30) no coinciden exactamente con los de
la comparación final (2.05 y 4.28), y no se puede comprobar de dónde sale la diferencia.

### 12.4 Pendiente

- La causa de las dos discrepancias.
- No se comprobó el «tejado» de (2-1-3) y (2-1-2) que describe MONTY (§3.1.9). Los mapas
  finales están en `barridos/beta_16_16_16.mapas.pkl`, pero no se han mirado.
- Sigue en pie un supuesto del motor: si una estructura tuviera GU no equivalentes por
  simetría (Z′ > 1) con energías totales distintas, Δμ = 0 con E_cr = Σφ/Z dejaría de ser
  la coexistencia a T > 0. Un primer control P1, con 14.1 y 5.5 kT por subred, daba
  S(Δμ = 0) ≈ −0.03. Las tres grasas tienen todas sus GU equivalentes, así que no les
  afecta.
- La corrección de precisión del Fenwick no se llevó a `KMC3D` (congelado). Solo
  importaría con tasas que abarquen muchos órdenes de magnitud.

---

## 13. Cómo reproducirlo

Desde la raíz del repositorio, con los paquetes de `requirements.txt` (en esta máquina,
con el `PYTHONPATH` del `.env/` de kMC_Malaria; ver `CLAUDE.md`):

```bash
# tests de la validación (26; unos 11 s)
python -m unittest tests.test_basis_graph tests.test_slab tests.test_grasas

# regenerar y comprobar los grafos de las grasas (--solo-comprobar no escribe nada)
python scripts/transcribir_grasas.py --solo-comprobar

# volver a leer las Figs. 2–4 (--sin-figura no escribe la figura de control)
python scripts/digitalizar_monty.py --sin-figura

# barrido de una grasa: la semilla 1 en toda la rejilla...
python scripts/run_monty.py --grafo data/monty2004/beta_16_16_16.json --dmu-kcal 0 20 0.5
# ...y las semillas 2 y 3 en la zona de subida
python scripts/run_monty.py --grafo data/monty2004/beta_16_16_16.json --dmu-kcal 0 20 0.5 \
    --semillas 2 3 --solo-subida 0.02 0.98

# Kossel en kT
python scripts/run_monty.py --grafo kossel --phi 4 --caras "(001)" "(111)" --dmu 0 6 0.25
```

`run_monty.py` y `transcribir_grasas.py` (sin `--solo-comprobar`) **escriben** en
`outputs/` y en `data/monty2004/`. Los barridos son reanudables y no repiten puntos, pero
`CLAUDE.md` pide no sobrescribir `outputs/` sin que se pida. Los barridos de las basales
usaron otras rejillas (§9.11).

Desde Python:

```python
from kmc3d import monty
from kmc3d.parallel import run_parallel

tareas = monty.sticking_grid({"graph": "kossel", "phi": 4.0, "size": (40, 40)},
                             ["(001)", "(111)"], delta_mu=[0.5, 1, 2, 4], seeds=[1, 2])
df = monty.results_frame(run_parallel("kmc3d.monty:sticking_point", tareas))
monty.onset_table(df)
```

---

## 14. Incoherencias encontradas al escribir este documento

Ninguna afecta a los resultados.

1. `data/monty2004/README.md` dice que `references/papers/MONTY2004/` «no se versiona»,
   pero los 52 archivos de `references/` (los tres artículos) están en git.
2. Las conclusiones del notebook (punto 3) dicen que en Kossel la simetría
   partícula-hueco se cumple «dentro del 2 % cerca del umbral de (001) (|z| < 1)». Es
   cierto para Δμ ≥ 1. En Δμ = 0.5, la (001) da un cociente de 2.2 con z = 1.8 (casi no
   crece; es compatible con el ruido, pero no está dentro del 2 %). Este documento lo
   dice así en el §9.4.
3. Los CSV de `barridos/` guardan en la columna `graph` la **ruta absoluta** del JSON
   (`/home/sggphysics/...`). No afecta al notebook, que no usa esa columna, pero hace los
   CSV dependientes de la máquina.
4. [`SlabKMC.record`](kmc3d/slab.py#L583) dice en su docstring que guarda «W», pero guarda
   el peso total del Fenwick (`_fw.total`), no la rugosidad. `history_frame` lo llama
   `W_tot`, que es más claro.
5. `PLAN_3DkMC.md` §11.4 da, en la sensibilidad de β-16.16.16, 2.08 y 4.30 para los
   grupos 2 y 3 con la Tabla 2, y la tabla de grupos del mismo apartado da 2.05 y 4.28.
   La corrida de sensibilidad no está guardada, así que no se puede saber de dónde sale
   la diferencia (§12.3).
6. En `.descartables/` (no versionado) hay dos juegos de cachés anteriores de la parte A,
   del 24 de noviembre: `outputs_03_validacion_monty_v1/` (`caras_opuestas.pkl` y
   `equilibrio.pkl`, de las 19:52) y `outputs_03_validacion_monty_v2/` (`equilibrio`,
   `kossel_curvas`, `kossel_gamma`, `kossel_mapas` y `supercelda`, de las 20:24). Las
   cachés actuales son de las 19:27 a las 20:43 del mismo día. La caché de caras opuestas
   se llama ahora `caras_opuestas_monty.pkl`, lo que sugiere que la anterior usaba otras
   reglas, pero el repositorio no documenta por qué se apartaron.
