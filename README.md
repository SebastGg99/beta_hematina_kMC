# beta_hematina_kMC: kinetic Monte Carlo 3D de crecimiento cristalino

Motor kMC (BKL, sin rechazo) para un **cristal finito que crece por todas sus caras**.
La anisotropía sale de un **grafo de enlaces** sobre una red de Bravais con una unidad
de crecimiento por celda, con cualquier celda (triclínica incluida). Las ideas vienen de
MONTY y CrystalGrower. Diseño, ecuaciones, fases y decisiones abiertas:
[`PLAN_3DkMC.md`](PLAN_3DkMC.md). Fundamentos teóricos:
[`teoria/teoria_3DkMC.pdf`](teoria/teoria_3DkMC.pdf).

Reutiliza `src.common` (numérica, E/S) y `src.analysis` (observables de superficie) del
motor (2+1)D, y usa `src.static` para un test de correspondencia con ese modelo. Ver
[Código reutilizado](#código-reutilizado).

La explicación completa del modelo, del código, de los notebooks y de los resultados
está al final de este README, en
[Explicación detallada del proyecto](#explicación-detallada-del-proyecto).

## Código reutilizado

Este proyecto se desarrolló en la carpeta `3DkMC/` del repositorio
[kMC_Malaria](https://github.com/SebastGg99/kMC_Malaria) y se trasladó aquí el
2026-11-16 con sus archivos sin cambios, salvo las rutas:

- El contenido de `3DkMC/` está en la raíz de este repositorio.
- `src/` es una **copia sin modificar** del `src/` de kMC_Malaria, tal como estaba en el
  árbol de trabajo el 2026-11-16 (commit `5fbe643` más cambios sin confirmar en
  `src/analysis/` y `src/plotting/`). Se copia entero porque cualquier `import src.*`
  ejecuta `src/__init__.py`, que carga también `src.dynamic` y `src.plotting`.
- `kmc3d/_paths.py` busca ahora `src/` junto a `kmc3d/` (antes, dos niveles más arriba).
  Fuera de esto solo cambian docstrings y comentarios con rutas.

Si `src/` cambia en kMC_Malaria, aquí hay que volver a copiarlo a mano. Lo que usa
`kmc3d`:

| Módulo de `src` | Dónde se usa |
|---|---|
| `src.common.numerics._safe_exp` | `kmc3d/rates.py` |
| `src.common.io` (`save_json`, `load_json`, `save_pickle`, `git_commit`, `find_repo_root`) | `kmc3d/io.py` |
| `src.analysis.surface_observables` | `kmc3d/analysis.py` (observables de una cara) |
| `src.static`, `src.analysis.adsorption` | `tests/test_rates.py` (correspondencia con `KMC_BKL_Static`) |

## Uso rápido

```python
import sys; sys.path.insert(0, "<ruta>/beta_hematina_kMC")   # o abrir desde la raíz
from kmc3d import KMC3D, SplitRates, presets, seeds
from kmc3d import analysis as an, viz

g = presets.beta_hematin()                     # celda P-1 real + energías provisionales
kmc = KMC3D(g, SplitRates.symmetric(g, delta_mu=1.0), seeds.sphere(70.0, g.cell),
            rng_seed=1, track_faces=presets.BETA_HEMATIN_FACES)
snaps, stats = kmc.run(n_max=40_000, max_events=2_000_000, snapshot_every=10_000)

R = an.face_growth_rates(an.face_mean_series(snaps, g, presets.BETA_HEMATIN_FACES))
forma = an.shape_descriptors(snaps[-1][1], g.cell)
```

Visualización (`kmc3d.render`, matplotlib, sin WebGL):

```python
from kmc3d import render
render.render_crystal(snaps[-1][1], g.cell, presets.BETA_HEMATIN_FACES)   # superficie por faceta
caras, areas = an.wulff_faces(an.family_rates(R), g.cell)                 # Wulff cinético
render.plot_polyhedron(caras, presets.BETA_HEMATIN_FACES, cell=g.cell)
render.plot_thickness_maps(snaps[-1][1], g.cell)                           # espesor tipo TEM
anim = viz.animate_growth_3d(snaps, g.cell, color_by="facet", faces=presets.BETA_HEMATIN_FACES)
```

Difusión superficial (opcional; sin ella las trayectorias no cambian):

```python
from kmc3d.rates import SurfaceDiffusion
dif = SurfaceDiffusion(g, k_d=0.05, hop_vectors="bonds")   # o "cube18", "cube26"
kmc = KMC3D(g, SplitRates.symmetric(g, 1.0), seeds.sphere(70.0, g.cell), rng_seed=1, diffusion=dif)
```

La tasa de salto es k_d·exp[−(E_origen − E_kink)] por dirección, con balance detallado
respecto de la energía de enlace. Los destinos no válidos se rechazan (paso nulo). En un
config JSON va como bloque `"diffusion": {"k_d": ..., "hop_vectors": ...}`.

Calibración con la morfología y corridas en paralelo:

```python
from kmc3d import calibration as cal
res = cal.run_candidates([{"nombre": "a", "delta_mu": 1.5, "overrides": {"[001]": 3.0}},
                          {"nombre": "b", "delta_mu": 1.5, "scale": 1.2}])
cal.results_frame(res)        # métricas de forma, 6 criterios y pérdida J
```

`kmc3d.parallel.run_parallel("modulo:funcion", lista_de_params)` corre cualquier función
importable en varios procesos (con `subprocess`; funciona dentro de Jupyter).

Otros grafos: `presets.kossel(phi)`, `presets.anisotropic_cubic(phi_x, phi_y, phi_z,
phi_xy=..., ...)`, `presets.beta_hematin(energies={"[001]": 3.5}, scale=1.3)`, o un
`CrystalGraph(cell, [BondType((u, v, w), phi), ...])` propio.

Tasas (`kmc3d.rates`):
- `SplitRates.gilmer` y `SplitRates.symmetric`, o `SplitRates(a_mu, b_E)` en general.
  Todas cumplen balance detallado.
- `AdaptiveRates`: la forma del motor estático 2D (Nagpal), solo para comparar.

## Desde la línea de comandos

```bash
python scripts/run_3d.py --config configs/beta_hematin.json
python scripts/run_3d.py --config configs/kossel_smooth.json --delta-mu 0.5 1 2 --seeds 1 2 3
```

Cada corrida se guarda en `outputs/<nombre>_dmu_<Δμ>_seed_<s>/` con
`metadata.json` (grafo, tasas, parámetros, git commit), `snaps.npz` e `history.csv`.
Se cargan con `kmc3d.io.load_run`. El §8 del notebook 01 las resume.

Para las curvas de fracción de adhesión de MONTY (una superficie periódica por cara):

```bash
python scripts/run_monty.py --grafo kossel --phi 4 --caras "(001)" "(111)" \
    --dmu 0 6 0.25 --semillas 1 2 3
```

Los resultados se añaden a `outputs/03_validacion_monty/barridos/<grafo>.csv`, y un
barrido interrumpido se reanuda con la misma orden (ver `data/monty2004/README.md` para
las grasas). Para añadir semillas solo donde la curva sube, sin repetir las mesetas
S ≈ 0 y S ≈ 1, se añade `--solo-subida 0.02 0.98`.

## Contenido

| Ruta | Qué es |
|---|---|
| `kmc3d/geometry.py` | `Cell` (matriz real y recíproca, d_hkl, normales), índices de Miller |
| `kmc3d/graph.py` | `BondType`, `CrystalGraph`: códigos de vecindad, E_slice/E_att, caras F/S/K |
| `kmc3d/presets.py` | Kossel, cúbico anisótropo, β-hematina (celda, caras, energías provisionales) |
| `kmc3d/rates.py` | `SplitRates`, `AdaptiveRates`, `SurfaceDiffusion`, `delta_mu_from_sigma` |
| `kmc3d/fenwick.py` | árbol de Fenwick para elegir la clase de evento en O(log K) |
| `kmc3d/engine.py` | `KMC3D`: motor BKL incremental, caja que se amplía sola, seguimiento de caras |
| `kmc3d/seeds.py` | semillas: cubo, caja, esfera, poliedro (hkl) |
| `kmc3d/analysis.py` | posición y velocidad de caras, forma, Wulff cinético (caras y áreas), facetas y áreas del cristal kMC, fragmentos, mapas de alturas por cara, probabilidad de unión |
| `kmc3d/render.py` | superficie coloreada por faceta, poliedros de Wulff, proyecciones de espesor |
| `kmc3d/viz.py` | vóxeles con la celda real, proyecciones, D(t), mapas de alturas, animación |
| `kmc3d/calibration.py` | calibración de β-hematina con la morfología (criterios, corridas, tabla) |
| `kmc3d/parallel.py` | corridas independientes en paralelo con `subprocess` |
| `kmc3d/experiments.py` | experimentos de difusión del notebook 02 (Kossel, varilla) |
| `kmc3d/io.py` | guardar/cargar corridas, config JSON -> motor |
| `kmc3d/basis_graph.py` | `BasisGraph`: grafo con Z unidades por celda (formato de MONTY), kcal/mol ↔ kT, simetría, energías de capa por corte, celda de capa (`slice_cell`) |
| `kmc3d/slab.py` | `SlabKMC`: superficie (hkl) con contorno periódico (modo *slab* de MONTY); `MontyRates` (λ1, λ2) |
| `kmc3d/monty.py` | validación con MONTY: curvas S(Δμ) por cara, umbrales, comparación con la referencia |
| `configs/` | `kossel_smooth`, `anisotropic_needle`, `beta_hematin` |
| `scripts/run_3d.py` | corridas y barridos desde un config |
| `scripts/run_monty.py` | barridos S(Δμ) por cara con `SlabKMC` (CSV reanudable) |
| `scripts/digitalizar_monty.py` | digitaliza las Figs. 2–4 de MONTY y comprueba la referencia |
| `scripts/transcribir_grasas.py` | transcribe los grafos de las grasas de MONTY (Tablas 2 y 3 de Hollander et al. 2003) a `data/monty2004/*.json` y los comprueba |
| `data/monty2004/` | referencia digitalizada de MONTY y grafos de las grasas (Hollander et al. 2003) |
| `notebooks/01_primeros_resultados.ipynb` | validación (Kossel), anisotropía, β-hematina |
| `notebooks/02_difusion_visualizacion_calibracion.ipynb` | difusión, visualizaciones nuevas, calibración de β-hematina |
| `notebooks/03_validacion_monty.ipynb` | validación con MONTY (Boerrigter et al. 2004): metodología y grasas |
| `teoria/` | documento teórico (`teoria_3DkMC.tex`/`.pdf`) y `make_figures.py` |
| `outputs/` | figuras y cachés de los notebooks |
| `src/` | copia del motor (2+1)D de kMC_Malaria (ver [Código reutilizado](#código-reutilizado)) |
| `docs/` | documentación con Sphinx (ver [Documentación](#documentación)) |
| `tests/` | 100 tests, unos 25 s |

## Documentación

`docs/` tiene la documentación con Sphinx: páginas en Markdown (MyST), tema de Read the
Docs y la referencia de la API generada desde los docstrings (autodoc + autosummary).
Sigue la estructura del [tutorial de Sphinx](https://www.sphinx-doc.org/en/master/tutorial/index.html).

```bash
pip install -r docs/requirements.txt
cd docs
make html        # docs/build/html/index.html
make doctest     # comprueba los ejemplos >>> de la guía de uso
```

`docs/build/` y `docs/source/generated/` se generan al compilar y no se versionan. El
logo se regenera con `python docs/make_logo.py`.

Se publica en <https://sebastgg99.github.io/beta_hematina_kMC/> con
`.github/workflows/docs.yml`, que corre en cada push a `main` (o a mano, en la pestaña
Actions). El workflow instala `requirements.txt` y `docs/requirements.txt` con Python
3.14, compila con `-W` y pasa `make doctest`; si algo falla, no publica. Hay que
configurar una sola vez **Settings → Pages → Source = «GitHub Actions»** en GitHub.

## Tests

```bash
python -m unittest discover -s tests      # desde la raíz del repositorio
```

Cubren la geometría (recíproca de β-hematina frente a Solomonov et al. 2007), el grafo
(Hartman-Perdok, Kossel F/S/K) y las tasas (balance detallado, correspondencia con
`KMC_BKL_Static`). Del motor comprueban que el estado incremental coincide con una
reconstrucción, la conservación, el determinismo y el pickle. También hay comprobaciones
físicas: signo de Δμ, caras lisas frente a rugosas y aguja con enlaces anisótropos. La
difusión tiene balance detallado comprobado por enumeración, y sin difusión las
trayectorias son idénticas a las de antes (`test_diffusion`). También hay tests de las
áreas de Wulff y de facetas, de los criterios de calibración y del ejecutor paralelo. El motor de
superficie (`test_slab`, `test_basis_graph`) tiene sus propios tests: `MontyRates` frente
a `SplitRates`, estado incremental frente a reconstrucción, energías de sitio contadas a
mano con base > 1, supercelda y celda de capa. `test_grasas` comprueba los grafos de las
grasas de MONTY frente a la Tabla 3 de Hollander et al. (2003) y su morfología de energía
de unión (Fig. 1 de MONTY).

## Rendimiento

Python puro: unos 80 000 eventos/s en Kossel (6 vecinos) y unos 31 000 en β-hematina
(14 vecinos). El coste por evento no depende del tamaño del cristal.

Con difusión, la mayoría de los eventos son saltos y una parte se rechaza. En
β-hematina con tasas simétricas, la tasa de salto de un adátomo débil es enorme frente a
su despegue (E_kink ≈ 10 kT). Con k_d = 0.1 se necesitan 8 veces más eventos y 12 veces
más tiempo (notebook 02, §4.7).

## Explicación detallada del proyecto

Esta sección explica el proyecto de principio a fin: qué problema aborda, cómo es el
modelo, qué hace cada parte del código, qué contiene cada notebook y qué resultados hay
hasta ahora. Las secciones anteriores siguen siendo la referencia rápida de uso. Los
enlaces a clases y funciones llevan a la línea donde se definen (en GitHub y en el
visor de Markdown de VS Code). Corresponden al código del 2026-11-26: si se edita un
módulo, algunos pueden quedar unas líneas desplazados.

**Índice**

- [Qué problema aborda](#qué-problema-aborda)
- [Unidades y convenciones](#unidades-y-convenciones)
- [Cómo encajan las piezas](#cómo-encajan-las-piezas)
- [Geometría de la red](#geometría-de-la-red)
- [Grafo de enlaces y grafos predefinidos](#grafo-de-enlaces-y-grafos-predefinidos)
- [Modelos de tasas y difusión superficial](#modelos-de-tasas-y-difusión-superficial)
- [El motor KMC3D](#el-motor-kmc3d)
- [Semillas](#semillas)
- [Análisis de cristales](#análisis-de-cristales)
- [Visualización](#visualización)
- [Entrada y salida, configs y scripts](#entrada-y-salida-configs-y-scripts)
- [Calibración de β-hematina con la morfología](#calibración-de-β-hematina-con-la-morfología)
- [Corridas en paralelo y experimentos](#corridas-en-paralelo-y-experimentos)
- [Validación con MONTY: superficie periódica y base mayor que 1](#validación-con-monty-superficie-periódica-y-base-mayor-que-1)
- [Notebooks y resultados](#notebooks-y-resultados)
- [Estado del proyecto, decisiones abiertas y limitaciones](#estado-del-proyecto-decisiones-abiertas-y-limitaciones)
- [Qué comprueba cada archivo de tests](#qué-comprueba-cada-archivo-de-tests)
- [Teoría, documentación y referencias](#teoría-documentación-y-referencias)

### Qué problema aborda

El parásito de la malaria neutraliza el hemo libre cristalizándolo en **hemozoína**. Su
análogo sintético es la **β-hematina**, un cristal triclínico P-1 con forma de aguja o
lámina alargada según el eje c. Algunos antimaláricos (las quinolinas, como la
cloroquina) se adsorben en caras concretas e inhiben el crecimiento. Para estudiar eso
con simulación hace falta un modelo en el que **cada cara crezca a su propia velocidad**
y la forma del cristal salga sola.

El modelo de partida, en [kMC_Malaria](https://github.com/SebastGg99/kMC_Malaria), es
(2+1)D: una altura por columna sobre una sola cara (001) periódica. Este proyecto da el
paso a un kMC **3D**:

- el cristal es **finito** y crece o se disuelve **por todas sus caras a la vez**, con
  voladizos y huecos permitidos (no es SOS);
- la anisotropía no se impone a mano. Sale de un **grafo de enlaces** sobre la red de
  Bravais real, con una energía por tipo de enlace. Cada cara corta unos enlaces u
  otros, y de ahí salen su carácter (F, S o K) y su velocidad;
- la unidad de crecimiento es una por celda. En β-hematina es exacta para la
  topología: P-1 con Z = 2 hemos forma **un dímero centrosimétrico por celda**.

Las ideas vienen de MONTY (Boerrigter et al. 2004: grafo cristalino, una superficie
(hkl) periódica) y CrystalGrower (Anderson et al. 2017: el cristal entero). La
implementación es propia, en Python puro (numpy, pandas y matplotlib).

> **Aviso.** Las energías de enlace de β-hematina son **efectivas y provisionales**,
> tanto las de `kmc3d/presets.py` como las calibradas con la morfología. Sirven para
> explorar el modelo, no para sacar conclusiones cuantitativas sobre β-hematina.

### Unidades y convenciones

- **Energías** en kT. φ > 0 es atractiva. En la validación con MONTY, las energías de
  las grasas van en kcal/mol y se pasan a kT con la temperatura del artículo.
- **Fuerza impulsora:** Δμ/kT = ln(1 + σ), con σ = C/C_eq − 1, la misma convención que
  la línea (2+1)D ([`delta_mu_from_sigma`](kmc3d/rates.py#L44)). Δμ > 0 crece y Δμ < 0
  disuelve.
- **Tiempo** en unidades de 1/k0 (k0 = 1 por defecto; decisión D7).
- **Distancias** en unidades de la celda: 1 en los cristales cúbicos de prueba y Å en
  β-hematina.
- **Notación:** `(01-1)` es la cara (0 1 −1), `{100}` una familia de caras y `[10-1]`
  un vector de red. Los índices (hkl) se reducen a coprimos: (200) es la misma cara que
  (100) ([`reduce_hkl`](kmc3d/geometry.py#L26)).
- **Coordenadas:** el motor trabaja con índices enteros (i, j, k) de la red. Las que
  devuelve son relativas al centro de la semilla y no cambian cuando la caja se amplía.

### Cómo encajan las piezas

```
  geometry.py        graph.py / presets.py         rates.py
    Cell  ─────────►  CrystalGraph  ────────────►  SplitRates / AdaptiveRates
                           │                       SurfaceDiffusion (opcional)
                           │                               │
  seeds.py: semilla ───────┴────────►  KMC3D (engine.py)  ◄┘
                                             │
                         snaps = [(t, coords)], stats["history"]
                                             │
         analysis.py: caras, velocidades, forma, Wulff, facetas, mapas de alturas
                                             │
         render.py, viz.py: figuras          calibration.py, experiments.py: estudios
         io.py: guardar y cargar corridas    parallel.py: réplicas en procesos aparte

  Validación con MONTY (módulos aparte, no tocan KMC3D):
    BasisGraph (basis_graph.py) ──► SlabKMC + MontyRates (slab.py) ──► monty.py: S(Δμ)
```

Una corrida típica sigue este camino:

1. Se elige la red y los enlaces: un grafo predefinido
   ([`presets.beta_hematin`](kmc3d/presets.py#L85), [`presets.kossel`](kmc3d/presets.py#L60))
   o un [`CrystalGraph`](kmc3d/graph.py#L57) propio.
2. Se elige el modelo de tasas sobre ese mismo grafo
   ([`SplitRates.symmetric`](kmc3d/rates.py#L126), [`SplitRates.gilmer`](kmc3d/rates.py#L121))
   y, si se quiere, la difusión ([`SurfaceDiffusion`](kmc3d/rates.py#L182)).
3. Se construye la semilla ([`seeds.sphere`](kmc3d/seeds.py#L28), [`seeds.cube`](kmc3d/seeds.py#L23)...).
4. [`KMC3D`](kmc3d/engine.py#L70) ejecuta eventos con [`KMC3D.run`](kmc3d/engine.py#L625)
   y devuelve snapshots `(t, coords)` y un resumen con el historial.
5. [`analysis`](kmc3d/analysis.py) mide las caras y la forma, y
   [`render`](kmc3d/render.py) / [`viz`](kmc3d/viz.py) dibujan el cristal.

### Geometría de la red

Módulo [`kmc3d/geometry.py`](kmc3d/geometry.py).

- [`Cell`](kmc3d/geometry.py#L61) guarda a, b, c, α, β, γ. Su
  [`matrix`](kmc3d/geometry.py#L72) tiene por filas a, b, c en cartesianas (a según x,
  b en el plano xy) y [`reciprocal`](kmc3d/geometry.py#L87) los vectores recíprocos sin
  el factor 2π (a_i · a*_j = δ_ij).
- Un plano (hkl) contiene los puntos de red con h·i + k·j + l·k = m entero. Planos
  consecutivos están separados d_hkl = 1/|h a* + k b* + l c*|
  ([`Cell.d_spacing`](kmc3d/geometry.py#L106)). La normal cartesiana sale de
  [`Cell.normal`](kmc3d/geometry.py#L111) y las coordenadas reales de
  [`Cell.to_cartesian`](kmc3d/geometry.py#L116).
- El motor solo usa índices enteros: la geometría real entra en d_hkl, en las normales
  y en las coordenadas cartesianas (figuras y descriptores de forma). Por eso la misma
  maquinaria sirve para una celda cúbica y para la triclínica de β-hematina.
- Utilidades de índices: [`reduce_hkl`](kmc3d/geometry.py#L26),
  [`hkl_label`](kmc3d/geometry.py#L39), [`parse_hkl`](kmc3d/geometry.py#L44),
  [`family`](kmc3d/geometry.py#L129) (±(hkl) con inversión) y
  [`unique_faces`](kmc3d/geometry.py#L140).

La celda de β-hematina ([`BETA_HEMATIN_CELL`](kmc3d/presets.py#L38)) es la de Pagola et
al. (2000): a = 12.196 Å, b = 14.684 Å, c = 8.040 Å, α = 90.22°, β = 96.80°,
γ = 97.92°. Su recíproca coincide con la de la nota 26 de Solomonov et al. (2007) dentro
de 3·10⁻⁵ Å⁻¹ y 0.1° ([`TestCell`](tests/test_geometry.py#L15)).

### Grafo de enlaces y grafos predefinidos

Módulos [`kmc3d/graph.py`](kmc3d/graph.py) y [`kmc3d/presets.py`](kmc3d/presets.py).

**Enlaces.** Un [`BondType`](kmc3d/graph.py#L37) es un vector de red v_t con energía
φ_t. Une la unidad en r con sus vecinas en r + v_t y r − v_t, así que un grafo con T
tipos de enlace da 2T vecinos por sitio (6 en Kossel, 14 en β-hematina). Un
[`CrystalGraph`](kmc3d/graph.py#L57) es una celda más una lista de enlaces.

**Código de vecindad.** El estado de un sitio se resume en un entero

  código = Σ_t n_t · 3^t ,  n_t ∈ {0, 1, 2} = vecinos ocupados del tipo t,

([`encode`](kmc3d/graph.py#L137), [`decode`](kmc3d/graph.py#L129)), y su energía de
enlace es E = Σ_t n_t φ_t ([`code_energy`](kmc3d/graph.py#L140)). Todos los sitios con
el mismo código tienen las mismas tasas, y en eso se basa el motor. Cada enlace se
reparte entre dos unidades, así que la energía de red por unidad y la de la posición
de media-cristal (kink) coinciden: E_cr = E_kink = Σ_t φ_t
([`lattice_energy`](kmc3d/graph.py#L97), [`kink_energy`](kmc3d/graph.py#L102)).

**Teoría de Hartman-Perdok.** Para una cara (hkl), un enlace está dentro de la capa
d_hkl si (hkl)·v_t = 0 ([`slice_attachment`](kmc3d/graph.py#L151)):

  E_slice = Σ_{hkl·v_t = 0} φ_t ,  E_att = Σ_{hkl·v_t ≠ 0} φ_t ,  E_slice + E_att = E_cr.

E_att se da con signo negativo, como en la literatura: más negativa = cara más rápida.
El modelo de energía de unión supone R_hkl ∝ |E_att|. Con una unidad por celda, cada
enlace es una cadena periódica, así que el carácter de la cara sale del rango de los
vectores de enlace de la capa ([`face_character`](kmc3d/graph.py#L158)): **F** (plana)
con rango 2, **S** (escalonada) con rango 1 y **K** (con kinks) si no hay ninguno. En
Kossel da {100} F, {110} S y {111} K. [`CrystalGraph.face_table`](kmc3d/graph.py#L167)
reúne todo en una tabla (d_hkl, E_slice, E_att, R_att relativa y carácter).

Otras utilidades: [`bond_table`](kmc3d/graph.py#L185),
[`with_energies`](kmc3d/graph.py#L206) (mismo grafo con otras energías) y
[`to_dict`](kmc3d/graph.py#L194) / [`from_dict`](kmc3d/graph.py#L200) (para los config
JSON).

**Grafos predefinidos.**

- [`kossel(phi)`](kmc3d/presets.py#L60): cúbico simple con la misma φ en x, y, z. Es la
  comprobación clásica.
- [`anisotropic_cubic(phi_x, phi_y, phi_z, ...)`](kmc3d/presets.py#L67): energía
  distinta por eje y, si se quiere, segundos vecinos diagonales (con ellos, las {110}
  pasan a ser F).
- [`beta_hematin(energies=None, scale=1.0)`](kmc3d/presets.py#L85): celda P-1 real y
  los siete vectores de enlace más cortos. `energies` sustituye enlaces concretos (por
  ejemplo `{"[001]": 3.5}`) y `scale` los multiplica todos, que equivale a cambiar la
  temperatura efectiva. Constantes asociadas:
  [`BETA_HEMATIN_FACES`](kmc3d/presets.py#L41) (las 9 caras que se siguen),
  [`BETA_HEMATIN_OBSERVED`](kmc3d/presets.py#L43) (morfología observada) y
  [`BETA_HEMATIN_ENERGIES_PROVISIONAL`](kmc3d/presets.py#L49).

Energías efectivas de β-hematina (φ/kT). Las provisionales se eligieron solo para que
|E_att| ordene las caras como se observa; las calibradas salen del notebook 02, §4
(ver [Calibración](#calibración-de-β-hematina-con-la-morfología)):

| Enlace | Longitud (Å) | Provisional | Calibrada (efectiva) | Interpretación |
|---|---|---|---|---|
| [001] | 8.04 | 2.4 | 3.0 | traslación más corta, apilamiento de porfirinas: eje de la aguja |
| [10-1] | 15.38 | 1.0 | 1.0 | cadenas de puentes de H O–H···O=C (a − c) |
| [01-1] | 16.77 | 1.1 | **2.3** | |
| [010] | 14.68 | 0.9 | 0.9 | |
| [011] | 16.71 | 0.5 | 0.5 | |
| [100] | 12.20 | 0.4 | **1.6** | |
| [101] | 13.79 | 0.3 | 0.3 | |

Con las provisionales, E_cr = 6.6 kT y la teoría de energía de unión ordena las caras
(100) < (010) < (110) ≈ (1-10) < (101) < (011) < (001) < (10-1) < (01-1), con (100) y
(010) como caras F laterales.

### Modelos de tasas y difusión superficial

Módulo [`kmc3d/rates.py`](kmc3d/rates.py).

Unir una unidad a un sitio de energía de enlace E cambia la energía libre en

  ΔG = −[Δμ + (E − E_kink)],

de modo que en equilibrio (Δμ = 0) la posición kink no gana ni pierde. Todas las tasas
se calculan por código de vecindad y se guardan en caché
([`RateModel`](kmc3d/rates.py#L51)): el motor solo las pide al crear una clase nueva.

- [`SplitRates(graph, delta_mu, k0, a_mu, b_E)`](kmc3d/rates.py#L106) es la familia
  general con balance detallado k+/k− = e^(−ΔG):

    k+ = k0 · exp(a·Δμ + b·(E − E_kink)) ,  k− = k0 · exp(−(1 − a)·Δμ − (1 − b)·(E − E_kink)).

  - [`SplitRates.gilmer`](kmc3d/rates.py#L121) (a = 1, b = 0): la unión no depende del
    sitio (Gilmer y Bennema 1972). Se usa para validar con Kossel.
  - [`SplitRates.symmetric`](kmc3d/rates.py#L126) (a = b = ½): reparto simétrico, del
    tipo de MONTY y CrystalGrower. Es el que se usa en β-hematina.
  - b > 0 hace la unión selectiva por sitio sin romper el balance detallado.
- [`AdaptiveRates`](kmc3d/rates.py#L142) reproduce la forma del motor estático 2D
  (Nagpal): k+ = K0 exp(S + Σ n_t δ_t / S), k− = K0 exp(φ0 − E). Solo sirve para
  comparar con la línea (2+1)D y **no** cumple balance detallado.
- [`SurfaceDiffusion(graph, k_d, hop_vectors)`](kmc3d/rates.py#L182) añade saltos de
  una unidad de superficie a un sitio vacío cercano, con tasa por dirección
  k_d · w_δ · exp[−(E_i − E_kink)]. La barrera es la energía de enlace del origen
  (Arrhenius, como Gilmer-Bennema), y el salto inverso cumple
  k(i → f)/k(f → i) = exp(E_f − E_i): balance detallado respecto de la energía de
  enlace, sin Δμ (N se conserva). Los vectores de salto son `"bonds"` (los enlaces,
  por defecto), `"cube18"` (más las diagonales de cara), `"cube26"` (más las de cubo) o
  una lista propia (decisión D9).
- [`rates_from_dict`](kmc3d/rates.py#L336) y
  [`diffusion_from_dict`](kmc3d/rates.py#L326) construyen las tasas desde un config.

Consecuencias que el modelo reproduce y los tests comprueban:

- Δμ < 0 disuelve y Δμ > 0 hace crecer.
- Un cristal finito necesita Δμ por encima de un valor crítico (Gibbs-Thomson). En un
  cubo de Kossel, el lado crítico es L* ≈ 2φ/Δμ: una semilla más pequeña se disuelve
  aunque Δμ > 0.
- Las caras lisas (φ alto) casi no avanzan a Δμ bajo, porque necesitan nucleación 2D;
  las rugosas avanzan ∝ Δμ.

### El motor KMC3D

Módulo [`kmc3d/engine.py`](kmc3d/engine.py), clase [`KMC3D`](kmc3d/engine.py#L70).
Es un kMC BKL (*n-fold way*, sin rechazo) con actualización **incremental**.

**Eventos.**
- Unión en un sitio vacío con al menos un vecino ocupado. Con
  `allow_enclosed=False` (por defecto, decisión D4), un hueco con todos los vecinos
  ocupados no recibe unidades: la solución no llega a él.
- Despegue de una unidad con al menos un vecino vacío.
- Salto (solo con `diffusion`): una unidad con algún vecino ocupado salta a un vecino
  vacío. Si el destino elegido no es válido (ocupado, sin otro vecino, cerraría un
  hueco o cruza una diagonal ocupada), el paso es **nulo**: el tiempo avanza y la
  configuración no cambia. Es exacto (aclarado de un proceso de Poisson) y se cuenta
  en `n_hop_rejected`.

**Clases y elección del evento.** Cada sitio elegible pertenece a una clase con clave
código·2 + tipo de evento; todos los sitios de una clase tienen la misma tasa. Los
miembros se guardan en listas con borrado *swap-and-pop*, y el peso n_c·r_c de cada
clase en un árbol de Fenwick ([`Fenwick`](kmc3d/fenwick.py#L15),
[`add`](kmc3d/fenwick.py#L24), [`find`](kmc3d/fenwick.py#L33)). Un paso
([`KMC3D.step`](kmc3d/engine.py#L514)) hace:

1. W = Σ_c n_c r_c y Δt = −ln(u1)/W (× `time_scale`);
2. elige la clase c con probabilidad n_c r_c/W en O(log K), y un sitio uniforme dentro
   de ella;
3. ejecuta el evento, suma ±3^t al código de los 2T vecinos y reclasifica 2T + 1 sitios.

El coste por evento es O(T + log K) e **independiente del tamaño del cristal**. Las
funciones del paso se crean como cierres con variables locales para que Python vaya más
rápido ([`_make_hot_path`](kmc3d/engine.py#L277)). El Fenwick se recalcula desde cero
cada `rebuild_every` = 20 000 eventos para evitar la deriva de redondeo, y si la clase
elegida está vacía se recurre a una selección exacta
([`_exact_class`](kmc3d/engine.py#L500)).

**Caja que crece sola.** El cristal vive en una caja con un margen vacío. Si una unidad
se une a menos de `margin` sitios del borde, la caja se amplía por ese lado
([`_check_margin`](kmc3d/engine.py#L602)) y las estructuras se reconstruyen de forma
vectorizada con numpy ([`_install`](kmc3d/engine.py#L157)). Es poco frecuente.

**Seguimiento de caras.** Para cada cara de `track_faces`, el motor mantiene un
histograma de los planos h·r ocupados ([`_track`](kmc3d/engine.py#L572)), así que
conoce en O(1) el plano más externo en +(hkl) y en −(hkl). Esa posición va al historial
en cada [`record`](kmc3d/engine.py#L619).

**Ejecutar y consultar.**
- [`run(t_end, max_events, n_max, n_min, record_every, snapshot_times, snapshot_every)`](kmc3d/engine.py#L625)
  ejecuta hasta la primera condición de parada y devuelve `(snaps, stats)`: `snaps` es
  una lista de `(t, coords)` con coordenadas int32 relativas y `stats` un resumen con
  el historial ([`history_frame`](kmc3d/engine.py#L743)).
- Consultas: [`occupied_coords`](kmc3d/engine.py#L693),
  [`surface_coords`](kmc3d/engine.py#L703), [`codes_at`](kmc3d/engine.py#L697),
  [`face_positions`](kmc3d/engine.py#L709) y [`class_table`](kmc3d/engine.py#L718)
  (una fila por clase: tipo, código, enlaces, tasa y número de sitios).
- [`set_delta_mu`](kmc3d/engine.py#L753) cambia Δμ y actualiza todas las clases (es la
  API pensada para un reservorio finito, aún sin acoplar).
- [`validate`](kmc3d/engine.py#L765) compara el estado incremental con una
  reconstrucción desde cero. Los tests la llaman tras miles de eventos y ampliaciones.
- El motor se puede guardar con pickle ([`__getstate__`](kmc3d/engine.py#L804)) para
  continuar una corrida.

**Reproducibilidad.** Los números aleatorios salen en bloques de
`np.random.default_rng(rng_seed)`: la misma semilla da la misma trayectoria.
[`TestNoDiffusionUnchanged`](tests/test_diffusion.py#L225) congela con hashes las
trayectorias sin difusión (numpy 2.5.3). Por eso no se debe cambiar el orden de consumo
del RNG en `engine.py`, `rates.py`, `graph.py` ni `seeds.py`. La difusión solo consume
números aleatorios cuando hay saltos, así que sin ella las trayectorias son idénticas a
las de antes de añadirla.

### Semillas

Módulo [`kmc3d/seeds.py`](kmc3d/seeds.py). Todas devuelven un array (N, 3) de índices
enteros centrado aproximadamente en 0.

- [`box(nx, ny, nz)`](kmc3d/seeds.py#L15) y [`cube(n)`](kmc3d/seeds.py#L23): bloques de
  celdas (en una celda triclínica son paralelepípedos).
- [`sphere(radius, cell)`](kmc3d/seeds.py#L28): unidades cuyo centro cartesiano está a
  menos de `radius` del origen. Es la semilla de β-hematina (70 Å), para no favorecer
  ninguna cara.
- [`polyhedron(distances, cell)`](kmc3d/seeds.py#L87) y
  [`polyhedron_vertices`](kmc3d/seeds.py#L54): cualquier forma limitada por caras (hkl).
  Sirve para semillas facetadas y para voxelizar formas de Wulff.

### Análisis de cristales

Módulo [`kmc3d/analysis.py`](kmc3d/analysis.py). Las funciones trabajan sobre
coordenadas (un snapshot) o sobre la lista de snapshots.

**Posición y velocidad de las caras.** La distancia de una cara al centro de la semilla
es D = m·d_hkl, con m el índice del plano. Hay dos medidas:
- el **plano más externo** ([`face_series`](kmc3d/analysis.py#L32), a partir del
  historial del motor): barato, pero sube con la rugosidad y con unidades sueltas, y
  sobrestima R de 1.5 a 3 veces en caras rugosas;
- el **plano medio del centro de la cara**
  ([`face_mean_plane`](kmc3d/analysis.py#L82),
  [`face_mean_series`](kmc3d/analysis.py#L102), a partir de snapshots): es la medida
  robusta y la que se usa para velocidades.

[`face_growth_rates`](kmc3d/analysis.py#L55) ajusta la pendiente de D(t) en la mitad
final de la corrida (régimen estacionario) y da R por cara y por familia;
[`family_rates`](kmc3d/analysis.py#L268) la convierte en un diccionario por familia.

**Forma.**
- [`shape_descriptors`](kmc3d/analysis.py#L143): dimensiones principales
  L1 ≥ L2 ≥ L3 a partir del tensor de inercia, relaciones de aspecto y eje largo como
  dirección de red.
- [`directional_extents`](kmc3d/analysis.py#L217): extensión a lo largo de direcciones
  dadas.
- [`cluster_labels`](kmc3d/analysis.py#L389) y
  [`largest_cluster`](kmc3d/analysis.py#L435): fragmentos conexos según el grafo. Con
  difusión y φ bajo se desprenden fragmentos, y las formas se miden sobre el mayor.

**Formas de Wulff.**
- Forma de energía de unión (R ∝ |E_att|):
  [`attachment_energy_rates`](kmc3d/analysis.py#L232) y
  [`attachment_energy_morphology`](kmc3d/analysis.py#L276).
- Forma de Wulff cinética, con las R medidas: voxelizada
  ([`morphology_from_rates`](kmc3d/analysis.py#L238)) o como poliedro continuo
  ([`wulff_shape_descriptors`](kmc3d/analysis.py#L180),
  [`wulff_samples`](kmc3d/analysis.py#L195)).
- Polígonos de cada cara y área por familia:
  [`polyhedron_faces`](kmc3d/analysis.py#L475) y
  [`wulff_faces`](kmc3d/analysis.py#L515).

**Facetas del cristal kMC.**
[`surface_normals`](kmc3d/analysis.py#L536) calcula la normal suavizada de cada unidad
de superficie (radio de 2.5 celdas), [`facet_labels`](kmc3d/analysis.py#L577) asigna
cada unidad a la familia (hkl) más próxima (como mucho a 20°) y
[`facet_areas`](kmc3d/analysis.py#L607) da el área de cada familia. Es una medida con
un sesgo conocido: las aristas y las zonas rugosas no se asignan, y el área de una cara
plana se subestima en un error ~1/L (25 % en una caja de 10 celdas de lado, 8 % en una
de 30).

**Superficie de una cara con los observables 2D.**
[`face_frame`](kmc3d/analysis.py#L286) construye una base entera unimodular de la cara
(u y v en el plano, w con (hkl)·w = 1). Con ella,
[`face_height_map`](kmc3d/analysis.py#L311) convierte la cara en una matriz de alturas
como las de la línea 2D, y
[`face_surface_observables`](kmc3d/analysis.py#L375) la analiza con
`src.analysis.surface_observables` (rugosidad W, densidad de escalones, islas,
longitudes de correlación). `src.analysis` supone contorno periódico y el recorte no lo
es, así que los observables con vecinos tienen un error de borde O(1/L).
[`face_depth_map`](kmc3d/analysis.py#L344) da la cara completa, sin recortar, para
dibujarla.

**Cinética por tipo de sitio.**
[`attachment_probabilities`](kmc3d/analysis.py#L444) da la probabilidad de que la
próxima unión ocurra en cada tipo de sitio, P_c = n_c k+_c / Σ n k+ (el análogo 3D de la
Fig. 8 de Nagpal et al.), y [`event_balance`](kmc3d/analysis.py#L462) el reparto de
eventos.

### Visualización

Todo con matplotlib y sin WebGL, que no tiene el visor de notebooks del autor.

- [`kmc3d/render.py`](kmc3d/render.py), vistas pensadas para leer la morfología:
  - [`render_crystal`](kmc3d/render.py#L151): superficie del cristal (caras expuestas
    de cada vóxel con la celda real, [`exposed_quads`](kmc3d/render.py#L116))
    coloreada por faceta y sombreada con la normal suavizada. Una faceta plana sale de
    un solo tono aunque sea de índices altos, con etiquetas (hkl) y la tríada a, b, c.
  - [`plot_polyhedron`](kmc3d/render.py#L250): el poliedro de Wulff continuo con los
    mismos colores, para compararlo lado a lado con el kMC.
  - [`plot_thickness_maps`](kmc3d/render.py#L352) y
    [`thickness_map`](kmc3d/render.py#L315): proyecciones de espesor a lo largo de
    columnas de la red, como una imagen de TEM y sin moiré.
  - [`face_colors`](kmc3d/render.py#L45): 8 tonos categóricos en orden fijo; la 9.ª
    familia y las siguientes van en gris con las aristas.
- [`kmc3d/viz.py`](kmc3d/viz.py), figuras generales:
  - [`plot_voxels`](kmc3d/viz.py#L57) (paralelepípedos con la celda real, para
    cristales pequeños), [`plot_surface_points`](kmc3d/viz.py#L96) y
    [`plot_projections`](kmc3d/viz.py#L119) (siluetas, cualquier tamaño);
  - [`plot_face_series`](kmc3d/viz.py#L146) (D(t) por cara) y
    [`plot_face_height_map`](kmc3d/viz.py#L173);
  - [`plot_face_maps`](kmc3d/viz.py#L401): un mapa 2D de cada cara vista desde fuera,
    con la altura de cada columna respecto de la terraza principal;
  - [`animate_growth_3d`](kmc3d/viz.py#L234): animación con un fotograma por snapshot,
    coloreada por tiempo de llegada, altura o faceta. En un notebook,
    `HTML(anim.to_jshtml())` da un reproductor que funciona en cualquier visor.
- [`kmc3d/viz_interactive.py`](kmc3d/viz_interactive.py):
  [`plot_growth_3d`](kmc3d/viz_interactive.py#L28) hace lo mismo con plotly (rotación
  con el ratón). Necesita plotly y WebGL, y es el único módulo que usa plotly.

### Entrada y salida, configs y scripts

[`kmc3d/io.py`](kmc3d/io.py) construye el motor desde un config JSON
([`engine_from_config`](kmc3d/io.py#L139)) con cinco bloques:

| Bloque | Qué define | Función |
|---|---|---|
| `"graph"` | `{"preset": ..., parámetros}` o un grafo completo | [`graph_from_config`](kmc3d/io.py#L101) |
| `"rates"` | `kind` (`gilmer`, `symmetric`, `split`, `adaptive`), `delta_mu` (o `sigma`, con Δμ = ln(1 + σ)), `k0` | [`rates_from_dict`](kmc3d/rates.py#L336) |
| `"seed"` | `shape` (`cube`, `box`, `sphere`, `polyhedron`) y su tamaño | [`seed_from_config`](kmc3d/io.py#L123) |
| `"engine"` | `rng_seed`, `track_faces`, `allow_enclosed`... | argumentos de [`KMC3D.__init__`](kmc3d/engine.py#L73) |
| `"run"` | condiciones de parada y frecuencia de registro y snapshots | argumentos de [`KMC3D.run`](kmc3d/engine.py#L625) |

Un bloque opcional `"diffusion"` activa la difusión. Las corridas se guardan con
[`save_run`](kmc3d/io.py#L49) y se leen con [`load_run`](kmc3d/io.py#L76):
`metadata.json` (grafo, tasas, parámetros, git commit), `snaps.npz`
([`save_snapshots`](kmc3d/io.py#L30)), `history.csv` y, si se pide, `kmc.pkl` con el
motor completo.

Configs incluidos:

| Config | Qué simula |
|---|---|
| [`configs/kossel_smooth.json`](configs/kossel_smooth.json) | Kossel con φ = 2, tasas de Gilmer y Δμ = 1: caras {100} lisas, validación de la fase 1 |
| [`configs/anisotropic_needle.json`](configs/anisotropic_needle.json) | cubitos con φ_x = 1.2, φ_y = 1.8 y φ_z = 3.0: aguja según z |
| [`configs/beta_hematin.json`](configs/beta_hematin.json) | β-hematina con energías provisionales, tasas simétricas, Δμ = 1.5 y semilla esférica de 40 Å |

Scripts (todos se lanzan desde la raíz del repositorio):

| Script | Qué hace |
|---|---|
| [`scripts/run_3d.py`](scripts/run_3d.py) | corridas y barridos (Δμ × semillas) desde un config, ver [Desde la línea de comandos](#desde-la-línea-de-comandos) |
| [`scripts/run_monty.py`](scripts/run_monty.py) | barridos S(Δμ) por cara con `SlabKMC`, en paralelo, a un CSV reanudable; `--solo-subida` añade semillas solo donde la curva sube |
| [`scripts/digitalizar_monty.py`](scripts/digitalizar_monty.py) | calibra por píxeles las Figs. 2–4 de MONTY, lista los cruces de cada nivel de S y dibuja la referencia sobre las figuras originales |
| [`scripts/transcribir_grasas.py`](scripts/transcribir_grasas.py) | transcribe las Tablas 2 y 3 de Hollander et al. 2003 a `data/monty2004/<grasa>.json` y comprueba la E_att de las redes conexas |

### Calibración de β-hematina con la morfología

Módulo [`kmc3d/calibration.py`](kmc3d/calibration.py). Ajusta las energías efectivas
para que **el kMC** (no solo E_att) dé la morfología observada (Solomonov et al. 2007):
agujas según c, caras laterales {100} (la mayor) y {010} con anchura/espesor ≈ 3:1,
extremos {011} y en menor medida {001}, y sin {0-11}. No usa velocidades
experimentales: solo la forma.

Cada candidato ([`run_candidate`](kmc3d/calibration.py#L153)) crece con tasas
simétricas desde una semilla esférica de 70 Å hasta N = 40 000.
[`morphology_metrics`](kmc3d/calibration.py#L94) mide sobre el fragmento mayor las
dimensiones L = √(12·var) a lo largo de c (L_c), de la anchura w (en (100) y
perpendicular a c) y del espesor T (normal a (100))
([`crystal_axes`](kmc3d/calibration.py#L80),
[`crystal_dimensions`](kmc3d/calibration.py#L88)), y la fracción de área de cada
familia con `facet_areas`. [`evaluate_criteria`](kmc3d/calibration.py#L115) comprueba
seis criterios:

| # | Criterio | Condición |
|---|---|---|
| 1 | aguja según c | eje largo a ≤ 15° de c y L_c/W ≥ 1.5 |
| 2 | anchura/espesor | 2 ≤ W/T ≤ 4.5 |
| 3 | laterales | ({100} + {010}) ≥ 75 % de la zona [001] y {100} es la cara mayor |
| 4 | extremos | {011} > {001} > 0 y ({011} + {001}) ≥ 50 % de las caras que cortan c |
| 5 | sin {0-11} | área de {01-1} < 3 % |
| 6 | estacionaria | W/T y L_c/W cambian menos de un 15 % (en log) entre N/2 y N |

Los umbrales son elecciones del módulo (constantes al principio del archivo), no datos
experimentales. El criterio 6 es una condición de validez: si una cara no crece, la
forma la fija la semilla. Una pérdida continua J (cuadrados de las violaciones
relativas más el error logarítmico de W/T respecto de 3) desempata candidatos con el
mismo número de criterios. [`run_candidates`](kmc3d/calibration.py#L198) los corre en
paralelo, [`results_frame`](kmc3d/calibration.py#L215) los ordena y
[`energies_from_params`](kmc3d/calibration.py#L72) traduce `scale` y `overrides` a
energías.

### Corridas en paralelo y experimentos

- [`run_parallel("modulo:funcion", lista_de_params)`](kmc3d/parallel.py#L37) ejecuta
  una función importable de nivel de módulo en varios procesos de Python lanzados con
  `subprocess`. Los parámetros y los resultados viajan en archivos pickle temporales.
  `multiprocessing` y `ProcessPoolExecutor` no sirven aquí: necesitan semáforos POSIX
  (`PermissionError` en `SemLock` dentro del sandbox) y "fork" da problemas en Jupyter.
  Como cada corrida lleva su `rng_seed`, el resultado no depende del número de procesos
  ([`default_processes`](kmc3d/parallel.py#L32): todos los núcleos menos 2). Con
  `processes=1` corre en serie, sin subprocesos, para depurar.
- [`kmc3d/experiments.py`](kmc3d/experiments.py) contiene los experimentos de difusión
  del notebook 02 como funciones para `run_parallel`:
  [`kossel_face_growth`](kmc3d/experiments.py#L45) (cubo de Kossel que crece; velocidad
  y rugosidad de las caras {100}), [`relax_rod`](kmc3d/experiments.py#L98) (varilla que
  solo difunde) y [`bonds_per_unit`](kmc3d/experiments.py#L29) (lo compacto que es un
  cristal).

### Validación con MONTY: superficie periódica y base mayor que 1

MONTY no simula un cristal finito sino **una superficie (hkl) con contorno periódico**,
y las grasas con las que se validó tienen **varias moléculas por celda**. Para
reproducir sus curvas de fracción de adhesión S(Δμ) hacían falta dos piezas nuevas, que
no tocan `KMC3D` ni sus trayectorias congeladas.

**Grafo con base** ([`kmc3d/basis_graph.py`](kmc3d/basis_graph.py)).
[`BasisGraph`](kmc3d/basis_graph.py#L108) tiene Z unidades de crecimiento (GU) por celda
en posiciones fraccionarias y enlaces [`BasisBond`](kmc3d/basis_graph.py#L75)
(i, j, Δ, φ) entre la GU i de la celda R y la GU j de la celda R + Δ.
- La energía de red por GU es E_cr = Σ_b φ_b / Z
  ([`lattice_energy`](kmc3d/basis_graph.py#L176)); con Z = 1 coincide con la de
  `CrystalGraph`.
- Unidades: [`kcal_to_kT`](kmc3d/basis_graph.py#L64),
  [`BasisGraph.to_kT`](kmc3d/basis_graph.py#L210) y
  [`scaled`](kmc3d/basis_graph.py#L204) (que también representa la interacción con el
  solvente U_moth de MONTY).
- Construcción: [`from_centers`](kmc3d/basis_graph.py#L259) completa la base y los
  enlaces con las operaciones de simetría,
  [`from_crystal_graph`](kmc3d/basis_graph.py#L222) convierte un `CrystalGraph` y
  [`supercell`](kmc3d/basis_graph.py#L227) describe el mismo cristal con una celda mayor.
- Hartman-Perdok con base: [`slice_energies`](kmc3d/basis_graph.py#L402) da E_slice,
  E_att y E_cut para un corte z0, [`best_termination`](kmc3d/basis_graph.py#L434) elige
  el corte plano de menor E_cut y [`face_table`](kmc3d/basis_graph.py#L451) lo resume.
- [`slice_cell`](kmc3d/basis_graph.py#L532): la celda de capa de MONTY, una base entera
  unimodular (u, v en el plano y w fuera) reducida por Lagrange-Gauss.

**Motor de superficie** ([`kmc3d/slab.py`](kmc3d/slab.py)).
[`SlabKMC(graph, hkl, rates, size=(L1, L2))`](kmc3d/slab.py#L144) simula la cara (hkl)
en una caja L1 × L2 periódica en el plano:
- sitios (a, b, c, s): celda a·u + b·v + c·w y GU s de la base. Abajo hay un sustrato
  congelado y encima capas que sí cambian; la superficie inicial es el mejor corte
  plano. La caja crece por arriba (crecimiento) y por abajo (disolución);
- el código de vecindad es la **máscara de bits** de los enlaces de la GU (la tabla de
  consulta de MONTY), y la clave de clase es (código, subred, tipo);
- reglas STS de MONTY: se une con al menos un enlace, también en un hueco cerrado
  (`allow_enclosed=True` por defecto, decisión del autor del 2026-11-24), y no se
  despega una GU totalmente enlazada;
- medidas de MONTY tras [`reset_counters`](kmc3d/slab.py#L613):
  [`sticking_fraction`](kmc3d/slab.py#L627) S = (N_growth − N_etch)/N_growth (ec. 22) y
  [`growth_rate`](kmc3d/slab.py#L636) R = d_hkl (N_growth − N_etch)/(N_slice t)
  (ec. 20). También [`height_map`](kmc3d/slab.py#L671),
  [`roughness`](kmc3d/slab.py#L687) y [`validate`](kmc3d/slab.py#L734);
- con las grasas, las tasas de clase van de 1e-35 a 1e13. Para que el redondeo no
  sesgue la elección, el Fenwick se reconstruye desde los pesos exactos cuando se ha
  restado una tasa más de 10⁶ veces mayor que el total
  ([`test_rounding_with_strong_bonds`](tests/test_slab.py#L228)).

[`MontyRates(delta_mu, lambda1, lambda2)`](kmc3d/slab.py#L71) son las ecs. 11–12 de
MONTY con x = E − E_cr. Son exactamente `SplitRates(a_mu = 1 − λ2, b_E = λ1)`
([`from_split`](kmc3d/slab.py#L107)); MONTY usa λ1 = λ2 = ½ (las simétricas). Con esas
tasas y esas reglas, la dinámica es **simétrica partícula-hueco**: crecer (hkl) a +Δμ es
lo mismo que disolver (−h−k−l) a −Δμ, lo que da una prueba exacta de todo el motor.

**Protocolo y análisis** ([`kmc3d/monty.py`](kmc3d/monty.py)).
[`sticking_point`](kmc3d/monty.py#L119) es un punto (cara, Δμ, semilla): `n_equil`
eventos de equilibrado, `reset_counters()` y `n_sample` de muestreo.
[`sticking_grid`](kmc3d/monty.py#L159) genera las tareas para `run_parallel` y
[`MONTY_PROTOCOLS`](kmc3d/monty.py#L45) guarda los protocolos del artículo. Después:
[`results_frame`](kmc3d/monty.py#L178), [`mean_curves`](kmc3d/monty.py#L186),
[`onset_table`](kmc3d/monty.py#L215) (Δμ en S = 0.1, 0.5 y 0.9, con
[`crossing`](kmc3d/monty.py#L194)), [`refine_points`](kmc3d/monty.py#L228),
[`group_faces`](kmc3d/monty.py#L250),
[`compare_with_reference`](kmc3d/monty.py#L283) (±20 % o ±1 kcal/mol),
[`order_agreement`](kmc3d/monty.py#L316) y [`plot_sticking`](kmc3d/monty.py#L334). Los
grafos se leen con [`load_graph_file`](kmc3d/monty.py#L56) y la referencia con
[`load_reference`](kmc3d/monty.py#L272).

**Datos** ([`data/monty2004/`](data/monty2004/README.md)):
`referencia_figuras.csv` (umbrales de las Figs. 2–4 digitalizados, por grupo de
caras), los grafos de las tres grasas (β-16.16.16, β′-10.12.10 y β′-16.16.14, con
Z = 2, 8 y 8) y `comprobacion_grafos.csv` (E_att frente a la Tabla 3 de Hollander).
Las decisiones de transcripción y las erratas del artículo están en su README. Los
textos (OCR) y figuras de los artículos están en `references/papers/` (MONTY2004,
Hollander2003 y Boerrigter2001).

### Notebooks y resultados

Los tres notebooks están en [`notebooks/`](notebooks/) y guardan sus figuras (y el 02 y
el 03, sus cachés `.pkl`) en `outputs/<nombre_del_notebook>/`. Se abren desde cualquier
carpeta del repositorio: la primera celda sube hasta encontrar `kmc3d/`. Con las cachés,
volver a ejecutar el 02 y el 03 no repite las corridas largas.

#### Notebook 01: primeros resultados

[`notebooks/01_primeros_resultados.ipynb`](notebooks/01_primeros_resultados.ipynb)
valida el motor con Kossel y hace la primera exploración de β-hematina con las energías
provisionales.

| § | Contenido |
|---|---|
| 2 | Grafos de Kossel y β-hematina, teoría de energía de unión y su forma |
| 3 | Kossel: tamaño crítico (Gibbs-Thomson) y caras lisas frente a rugosas |
| 4 | Anisotropía con cubitos |
| 5 | β-hematina: barrido en Δμ con tasas de Gilmer y simétricas, sensibilidad a las energías, animación y mapas por cara |
| 6 | Superficie de la cara (100) con los observables 2D de `src.analysis` |
| 7 | Probabilidad de unión por tipo de sitio |
| 8 | Análisis de corridas guardadas con `scripts/run_3d.py` |
| 9 | Conclusiones |

Resultados:

- **Tamaño crítico.** La frontera entre los cubos que crecen y los que se disuelven
  sigue L* = 2φ/Δμ. A Δμ = 0.5 se disuelven los cubos de L = 4 y 6 y crecen los de
  L ≥ 8 (L* = 8).

  ![Tamaño crítico de un cubo de Kossel](outputs/01_primeros_resultados/kossel_tamano_critico.png)

- **Caras lisas frente a rugosas.** Con φ = 3, la {100} prácticamente no avanza para
  Δμ ≤ 1 (R/k+ < 0.04): necesita nucleación 2D. Con φ = 1 avanza desde el Δμ más bajo.
- **El modelo 3D no es SOS.** En caras rugosas, R/k+ supera la ley de Wilson-Frenkel
  (1.6 frente a 0.63 con φ = 1 y Δμ = 1): los lados de los salientes son sitios de unión
  adicionales. El plano más externo sobrestima R unas 1.5 veces (2.5 frente a 1.65), y
  por eso se usa el plano medio.

  ![Velocidad de las caras {100} de Kossel frente a Δμ](outputs/01_primeros_resultados/kossel_R_vs_dmu.png)

- **Anisotropía con cubitos** (φ_x = 1.2, φ_y = 1.8, φ_z = 3.0, Δμ = 1).
  R(100) : R(010) : R(001) = 1 : 1.66 : 3.04, frente a 1 : 1.5 : 2.5 de E_att. El
  cristal es una aguja según z: la cinética amplifica la anisotropía porque la cara
  lenta es lisa.

  ![Cubitos anisótropos: posición de cada cara y cristal final](outputs/01_primeros_resultados/cubitos_anisotropos.png)

- **β-hematina con las energías provisionales: no sale la aguja.** Sale una lámina poco
  alargada (L1/L2 ≈ 1.1–1.3 y L2/L3 ≈ 2 a Δμ ≤ 1), aunque la forma de energía de unión
  sí es una aguja según c (L1/L2 ≈ 2). La {010} avanza entre 2.3 y 3.6 veces más rápido
  que la {100} (E_att predice 1.5), y las {110}, {1-10} y {101} son mucho más lentas de
  lo que predice E_att. La anisotropía cae al subir Δμ (rugosidad cinética).

  ![Velocidad relativa de cada cara de β-hematina frente a la predicción de E_att](outputs/01_primeros_resultados/bh_R_por_cara.png)

- **Sensibilidad.** Con [001] = 3.5 sale una aguja según c con L1/L2 ≈ 2. Si además se
  multiplican todas las energías por 1.3, L1/L2 ≈ 6, pero la (100) casi no crece y el
  espesor es el de la semilla: no es una forma estacionaria. La conclusión es que
  calibrar obliga a usar el kMC, y que la escala global de las energías importa tanto
  como su reparto.
- **Superficie de (100).** Entre Δμ = 0.75 y 2.5, la rugosidad W pasa de 0.52 a 0.81 y
  la densidad de escalones de 0.14 a 0.36.
- **Probabilidad de unión.** Con Gilmer solo refleja la abundancia de cada sitio (los
  de un vecino son el 20–27 %); con tasas simétricas dominan los sitios muy coordinados
  (los de 5 o más vecinos suman el 68–77 %). El modelo de tasas (decisión D2) no es un
  detalle.

Otras salidas en `outputs/01_primeros_resultados/`: forma de energía de unión
(`forma_energia_union_bh.png`), formas frente a Δμ (`bh_forma_vs_dmu.png`),
proyecciones y vóxeles de las variantes (`bh_variantes_proyecciones.png`,
`bh_voxeles.png`), mapas por cara (`bh_mapas_por_cara.png`), mapa de alturas de (100)
(`bh_mapa_alturas_100.png`), probabilidades de unión (`bh_probabilidad_union.png`), la
tabla del barrido (`bh_barrido.csv`) y la animación (`bh_crecimiento_3d.html`).

#### Notebook 02: difusión, visualización y calibración

[`notebooks/02_difusion_visualizacion_calibracion.ipynb`](notebooks/02_difusion_visualizacion_calibracion.ipynb)
añade la difusión superficial, las vistas de `render.py` y la calibración de β-hematina.

| § | Contenido |
|---|---|
| 0–1 | Revisión de pendientes del plan y configuración |
| 2 | Difusión: tasas, caras {100} de Kossel frente a k_d, relajación de una varilla |
| 3 | Visualizaciones: superficie por faceta, Wulff, espesores y animación por facetas |
| 4 | Calibración: método, sensibilidad, rejilla, robustez frente a la semilla, tamaño, cristal calibrado y efecto de la difusión |
| 5 | Conclusiones y pendientes |

Resultados de la difusión:

- **Acelera sobre todo las caras lisas.** Con k_d = 10, R/k+ se multiplica por ~5 con
  φ = 3 y Δμ = 1 (de 0.031 a 0.157) y por ~2.2 con φ = 2 y Δμ = 0.5: los adátomos llegan
  a los escalones antes de despegarse, como en Gilmer y Bennema.
- **Coste.** Con k_d grande, más de la mitad de los eventos son saltos y un 30–40 % se
  rechaza.
- **Vectores de salto.** Con `"bonds"`, una caja perfecta no puede cambiar (se
  rechazan todos los saltos). Con `"cube18"`, una varilla de 4 × 4 × 24 se compacta
  (L1/L2 de 6.2 a 1.0 con φ = 2.5).
- **Fragmentación.** Sin reservorio, con φ bajo, el cristal se evapora en un gas de red
  (con φ = 2.5 se pierde ~10 %). Por eso las formas se miden sobre el fragmento mayor.

Resultados de la calibración (energías **efectivas**):

- **Energías provisionales: 2 de 6 criterios** (Δμ = 1.5). Sale una lámina con el eje
  largo a 43° de c y extremos (101).
- **Mecanismo** (qué enlaces corta cada cara): (101) tiene en su plano [10-1] y [010] y
  es una cara F lenta; (011) solo es F si [100] es fuerte; [01-1] sube W/T y elimina
  {0-11}. Ningún cambio de un solo enlace cumple los 6 criterios.
- **Rejilla de 270 corridas** en Δμ, [001], [01-1], [100] y [101]: 7 cumplen 6/6 con la
  semilla 1 y **solo uno** con las 5 semillas: Δμ = 1.5, [001] = 3.0, [100] = 1.6,
  [01-1] = 2.3 y el resto como las provisionales. Con N = 40 000: W/T = 2.16 ± 0.10,
  L_c/W = 1.81 y eje a ~10° de c. Con N = 120 000 (3 semillas) sigue cumpliéndolos:
  W/T = 2.43 y L_c/W = 1.84–1.95.
- **E_att con las energías calibradas** ordena las caras como pide la observación:
  (100) < (010) < (011) < (110) < (001) < (01-1) < (101) < (10-1), aunque el ajuste se
  hizo con el kMC.
- **Difusión débil** (k_d ≤ 0.1): 7 de 8 corridas siguen cumpliendo los 6 criterios, y
  el coste se multiplica por 8 en eventos y por 12 en tiempo.
- **El Wulff cinético con las R de plano medio no reproduce el cristal kMC**: da
  (110)/(1-10) grandes y ninguna (010). La hipótesis (sin comprobar) es que en las caras
  no desarrolladas el plano medio mide una arista redondeada. Por eso la calibración
  usa las facetas del cristal.

![β-hematina calibrada (N = 120 000): superficie por faceta y Wulff cinético](outputs/02_difusion_visualizacion_calibracion/bh_calibrado_render.png)

Límites: los criterios son desigualdades cualitativas y hay una familia de soluciones;
W/T no llega a 3 en ningún candidato robusto; N = 120 000 son unos 55 nm, lejos de las
micras reales. La única afirmación comprobable es una hipótesis: con este modelo, la
morfología observada exige interacciones según [100] y [01-1] más fuertes que las
provisionales. Un cálculo de energías de par con un campo de fuerzas lo confirmaría o
lo descartaría (D3).

Otras salidas en `outputs/02_difusion_visualizacion_calibracion/`: Kossel frente a k_d
(`kossel_R_W_vs_kd.png`), relajación de la varilla (`varilla_relajacion.png`,
`varilla_formas.png`), cristal provisional (`bh_provisional_render_wulff.png`,
`bh_provisional_espesor.png`), sensibilidad y rejilla (`calibracion_sensibilidad.png`,
`calibracion_rejilla.png`), cristal calibrado (`bh_calibrado_espesor.png`,
`bh_calibrado_difusion.png`) y las cachés de `cache/`.

#### Notebook 03: validación con MONTY

[`notebooks/03_validacion_monty.ipynb`](notebooks/03_validacion_monty.ipynb) comprueba
que `kmc3d` reproduce las curvas S(Δμ) por cara de las tres grasas de MONTY (Figs. 2–4
de Boerrigter et al. 2004). El grafo de β-hematina aparece solo como grafo de prueba.

| § | Contenido |
|---|---|
| 2 | Parte A, metodología: tasas, equilibrio, simetría partícula-hueco, Kossel, superficie frente a cristal finito, supercelda, caras opuestas |
| 3 | Parte B, grasas: referencia digitalizada, grafos (Tabla 3 de Hollander y morfología de energía de unión de la Fig. 1) y curvas S(Δμ) frente a MONTY |
| 4 | Conclusiones y pendientes |

Resultados de la parte A (metodología):

- `MontyRates(λ1, λ2)` coincide exactamente con `SplitRates(1 − λ2, λ1)` en los 2187
  códigos de β-hematina.
- A Δμ = 0, S → 0 como 1/N en una cara lisa y como 1/√N en una rugosa.
- **Simetría partícula-hueco:** se cumple al 0.2 % en Kossel (2 % cerca del umbral) y
  con |z| ≤ 1 en un cristal P1 polar de juguete. Si los huecos cerrados no se llenan
  (la regla de `KMC3D`), la simetría se rompe en el P1 y S cambia hasta 0.14.
- **Kossel según Hartman-Perdok:** (001) tiene un umbral que sube con φ
  (Δμ(S = 0.1) = 0.24, 0.65, 1.20 y 1.85 kT para φ = 2–5), y (011) y (111) crecen desde
  Δμ = 0, cerca del límite de kinks 1 − e^(−Δμ). La energía de borde de Onsager queda
  entre las dos estimaciones de nucleación 2D.
- **Superficie frente a cristal finito:** el slab coincide con `KMC3D` cuando el
  cristal es grande (98–99 % con L = 48, frente a 65–78 % con L = 12).
- **Supercelda:** las curvas no cambian al describir el mismo cristal con base 2
  (dentro de un 1 %). **Caras opuestas:** coinciden en un P-1; en un P1 polar se
  separan un 5 % en S = ½, pero no en el umbral.

![Curvas S(Δμ) de Kossel para φ = 2–5](outputs/03_validacion_monty/kossel_S_vs_dmu.png)

Resultados de la parte B (grasas). Los grafos de Hollander et al. 2003 reproducen su
Tabla 3 (β′-10.12.10 entre −1.8 % y +2.9 %; β′-16.16.14 dentro del 0.4 % salvo una
errata probable; β-16.16.16 entre +0.2 % y +2.9 %). La morfología de energía de unión
sale con el aspecto de la Fig. 1 de MONTY (placa, aguja y hexágono). Δμ (kcal/mol) en
S = ½, media de 3 semillas; para las basales, en S = 0.1, comparado con el umbral del
texto:

| Grasa | Grupo: caras | MONTY | kmc3d |
|---|---|---|---|
| β-16.16.16 | 1: (1-11) | 0.95 | 0.93 |
| | 2: (-110) (1-10) | 2.25 | 2.05 |
| | 3: (-111) (1-1-1) | 4.53 | 4.28 |
| | 4: (2-1-3) (2-1-2) | 9.34 | 9.44 |
| | 5: (0-10) (0-11) (010) (2-1-1) (2-10) (0-1-1) | 9.59 | 9.60 |
| | 6: (100) (10-1) (-101) (20-3) (30-5) | 15.80 | 15.81 |
| | 7: (001), S = 0.1 | 60 | 59.6 |
| β′-10.12.10 | 1: (011) (013) (110) (112) (310) (610) (611) | 0.35 | 0.60 (0.46–0.70) |
| | 2: (211) | 4.97 | 4.91 |
| | 3: (101) (200) (201) | 14.64 | 14.38 |
| | 4: (002) | 46.07 | 41.41 |
| β′-16.16.14 | 1: (020) (0-21) (0-22) (0-11) | 0.54 | 0.48 |
| | 2: (310) (313) (314) (315) (316) (317) | 2.20 | 1.85 |
| | 3: (111) (112) (113) (1-14) | 3.17 | 3.77 (2.80–4.10) |
| | 4: (110) (11-1) | 4.46 | 4.09 |
| | 5: (205) (204) | 5.57 | 5.80 |
| | 6: (203) | 5.86 | 6.22 |
| | 7: (100) (202) (201) (30-1) | 6.90 | 6.80 |
| | 8: (001), S = 0.1 | 62 | 62.2 |

- Los **19 grupos** quedan dentro del objetivo (±20 % o ±1 kcal/mol) y el **orden de los
  grupos** es el de MONTY en las tres grasas. Las caras opuestas de β-16.16.16 coinciden
  dentro de 0.01 kcal/mol, y los cocientes de umbrales del texto (13 : 60, 12 : 43,
  7 : 13 y 2 : 12) salen en el mismo orden.
- **Dos discrepancias abiertas, que no son ruido:** la basal (002) de β′-10.12.10 sale
  un 10 % baja (41.4 frente a 46.1), y en β′-16.16.14 las caras (111), (112) y (113)
  van con (110) y (11-1) en vez de con (1-14), así que entre 1 y 5 kcal/mol MONTY tiene
  cuatro curvas y kmc3d tres. La causa no está resuelta (detalles en
  [`PLAN_3DkMC.md`](PLAN_3DkMC.md), §11.4).

![β-16.16.16: curvas S(Δμ) de kmc3d (líneas) y MONTY (círculos)](outputs/03_validacion_monty/beta_16_16_16_S_vs_dmu.png)

Otras salidas en `outputs/03_validacion_monty/`: equilibrio (`equilibrio_S_vs_N.png`),
simetría partícula-hueco (`particula_hueco.png`), mapas de alturas de (001) de Kossel
(`kossel_mapas_001.png`), energía de borde (`kossel_lnR_vs_inv_dmu.png`), slab frente a
cristal finito (`slab_vs_cristal_finito.png`, `cristal_finito_vs_L.png`), supercelda
(`supercelda.png`), caras opuestas (`caras_opuestas.png`), referencia digitalizada
(`referencia_digitalizada.png`), morfologías de energía de unión de las grasas
(`grasas_energia_union.png`), las curvas de las otras dos grasas
(`betap_10_12_10_S_vs_dmu.png`, `betap_16_16_14_S_vs_dmu.png`) y los barridos en
`barridos/` (un CSV y un `.mapas.pkl` por grasa).

### Estado del proyecto, decisiones abiertas y limitaciones

Fases de [`PLAN_3DkMC.md`](PLAN_3DkMC.md) (§0 y §6):

| Fase | Contenido | Estado |
|---|---|---|
| F1 | Núcleo: grafo, tasas, motor BKL incremental, tests | hecho |
| F2 | Análisis por cara, forma de energía de unión, mapas de alturas, figuras, E/S, modo *slab* | hecho (falta comparar el slab con `KMC_BKL_Static`) |
| F3 | β-hematina: celda, energías, calibración | celda y calibración con la morfología hechas; falta la cinética (AFM de (100)) y energías de un campo de fuerzas |
| F4 | Difusión superficial, reservorio finito, aditivos | difusión hecha; reservorio, aditivos (quinolinas) y tasas adaptativas 3D pendientes |
| F5 | Rendimiento | réplicas en paralelo hechas; compilación pendiente (numba necesita el visto bueno del autor) |
| F6 | Base > 1, grafo desde CIF | base > 1 hecha en el slab; en `KMC3D` y grafo desde CIF, pendiente |

Decisiones abiertas para el autor (§8 del plan) y su valor actual:

| | Decisión | Por defecto ahora |
|---|---|---|
| D1 | Unidad de crecimiento de β-hematina | dímero (una por celda) |
| D2 | Modelo de tasas | Gilmer para validar Kossel; simétrico para β-hematina |
| D3 | Origen de las energías de enlace | provisionales (y calibradas con la morfología, también efectivas) |
| D4 | ¿Se llenan los huecos cerrados? | no en `KMC3D`; sí en `SlabKMC`, como MONTY |
| D5 | Fuerza impulsora | Δμ constante |
| D6 | Conteo de enlaces al comparar con el 2D | cada línea con el suyo; el 2D no se toca |
| D7 | Escala de tiempo | k0 = 1 |
| D8 | Unidades sueltas | se despegan con su tasa |
| D9 | Vectores de salto | `"bonds"`; `"cube18"` para relajar formas |
| D10 | Barrera de salto | energía del origen |

Limitaciones que conviene tener presentes (§9 del plan):

- **Tamaño.** En Python puro se simulan cristales de 10⁵ a 10⁶ unidades (decenas de
  nm), lejos de las micras reales. Las relaciones de aspecto de un cristal pequeño están
  afectadas por las aristas y el tamaño crítico.
- **Rugosidad cinética.** A Δμ alto todas las caras se vuelven rugosas y la anisotropía
  se comprime: hay que comparar a Δμ comparables a los experimentales.
- **Posición de cara.** El plano más externo sobrestima R en caras rugosas; el plano
  medio puede subestimarla en caras no desarrolladas.
- **Semilla.** Si una cara casi no crece, su espesor lo fija la semilla y la forma no
  es estacionaria.
- **Difusión.** El coste sube mucho con k_d, sobre todo en β-hematina con tasas
  simétricas (E_kink ≈ 10 kT).
- **Energías provisionales.** Cualquier conclusión cuantitativa sobre β-hematina depende
  de D3.

### Qué comprueba cada archivo de tests

`python -m unittest discover -s tests` corre 100 tests en unos 25 s.

| Archivo | Qué comprueba | Clases |
|---|---|---|
| [`test_geometry.py`](tests/test_geometry.py) | celda real y recíproca de β-hematina frente a Solomonov et al. 2007; índices de Miller | [`TestCell`](tests/test_geometry.py#L15), [`TestIndices`](tests/test_geometry.py#L54) |
| [`test_graph.py`](tests/test_graph.py) | códigos de vecindad; Hartman-Perdok y Kossel {100} F, {110} S, {111} K | [`TestCodes`](tests/test_graph.py#L15), [`TestHartmanPerdok`](tests/test_graph.py#L43) |
| [`test_rates.py`](tests/test_rates.py) | balance detallado y kink neutro; `AdaptiveRates` frente a `KMC_BKL_Static` del 2D | [`TestSplitRates`](tests/test_rates.py#L18), [`TestAdaptiveVsStatic2D`](tests/test_rates.py#L61) |
| [`test_engine.py`](tests/test_engine.py) | Fenwick; estado incremental frente a reconstrucción; conservación, determinismo y pickle | [`TestFenwick`](tests/test_engine.py#L22), [`TestIncrementalState`](tests/test_engine.py#L43), [`TestDeterminism`](tests/test_engine.py#L92), [`TestSerialization`](tests/test_engine.py#L111) |
| [`test_physics.py`](tests/test_physics.py) | signo de Δμ, caras lisas frente a rugosas, aguja según el enlace fuerte | [`TestDrivingForce`](tests/test_physics.py#L30), [`TestSmoothVersusRough`](tests/test_physics.py#L39), [`TestAnisotropy`](tests/test_physics.py#L52) |
| [`test_diffusion.py`](tests/test_diffusion.py) | tasas de salto, balance detallado por enumeración, estado incremental con saltos y trayectorias sin difusión congeladas con hashes | [`TestHopRates`](tests/test_diffusion.py#L85), [`TestDetailedBalance`](tests/test_diffusion.py#L117), [`TestIncrementalWithHops`](tests/test_diffusion.py#L157), [`TestNoDiffusionUnchanged`](tests/test_diffusion.py#L225) |
| [`test_analysis.py`](tests/test_analysis.py) | base de una cara, mapas de alturas y descriptores de forma | [`TestFaceFrame`](tests/test_analysis.py#L18), [`TestHeightMaps`](tests/test_analysis.py#L27), [`TestShapes`](tests/test_analysis.py#L48) |
| [`test_morphology.py`](tests/test_morphology.py) | caras y áreas de poliedros de Wulff, facetas y su convergencia ~1/L, espesores, render (humo) y criterios de calibración | [`TestPolyhedronFaces`](tests/test_morphology.py#L21), [`TestFacets`](tests/test_morphology.py#L51), [`TestThickness`](tests/test_morphology.py#L81), [`TestRenderSmoke`](tests/test_morphology.py#L97), [`TestCalibrationCriteria`](tests/test_morphology.py#L119) |
| [`test_parallel.py`](tests/test_parallel.py) | `run_parallel` y los experimentos de difusión | [`TestParallel`](tests/test_parallel.py#L17), [`TestExperiments`](tests/test_parallel.py#L36) |
| [`test_basis_graph.py`](tests/test_basis_graph.py) | `BasisGraph`: equivalencia con `CrystalGraph`, supercelda, simetría, unidades y E/S, celda de capa | [`TestFromCrystalGraph`](tests/test_basis_graph.py#L30), [`TestSupercell`](tests/test_basis_graph.py#L54), [`TestFromCenters`](tests/test_basis_graph.py#L78), [`TestUnitsAndIO`](tests/test_basis_graph.py#L104), [`TestSliceCell`](tests/test_basis_graph.py#L124) |
| [`test_slab.py`](tests/test_slab.py) | `MontyRates` = `SplitRates`; estado incremental y energías contadas a mano; caras lisas y rugosas, equilibrio, simetría partícula-hueco y redondeo con enlaces fuertes | [`TestMontyRates`](tests/test_slab.py#L59), [`TestSlabState`](tests/test_slab.py#L83), [`TestSlabPhysics`](tests/test_slab.py#L166) |
| [`test_grasas.py`](tests/test_grasas.py) | JSON de las grasas al día con el script, Tabla 3 de Hollander, morfología de energía de unión y `--solo-subida` | [`TestGrasas`](tests/test_grasas.py#L18) |

### Teoría, documentación y referencias

- **Teoría:** [`teoria/teoria_3DkMC.pdf`](teoria/teoria_3DkMC.pdf) (fuente en
  [`teoria/teoria_3DkMC.tex`](teoria/teoria_3DkMC.tex), compilada con tectonic)
  desarrolla con detalle la geometría de la red, el grafo y el código de vecindad,
  Hartman-Perdok, la termodinámica y los modelos de tasas, el algoritmo BKL incremental
  (clases, Fenwick, caja), los observables, la validación con Kossel y la primera
  exploración de β-hematina. [`teoria/make_figures.py`](teoria/make_figures.py) genera
  sus figuras. Todavía no incluye la difusión, la calibración ni la validación con
  MONTY, y cita 47 tests y rutas `3DkMC/` (deuda conocida).
- **Plan:** [`PLAN_3DkMC.md`](PLAN_3DkMC.md) tiene el diseño, las ecuaciones, las fases,
  las decisiones abiertas y el registro detallado de resultados (§7.4, §7.5 y §11).
- **Documentación Sphinx:** <https://sebastgg99.github.io/beta_hematina_kMC/>, con
  introducción, modelo, β-hematina, validación con MONTY, notebooks, pruebas y la
  referencia de la API generada desde los docstrings (fuentes en
  [`docs/source/`](docs/source/)).
- **Referencias principales:** Bortz, Kalos y Lebowitz, *J. Comput. Phys.* 17, 10
  (1975) (n-fold way); Gilmer y Bennema, *J. Appl. Phys.* 43, 1347 (1972); Hartman y
  Perdok, *Acta Cryst.* 8, 49 (1955); Hartman y Bennema, *J. Cryst. Growth* 49, 145
  (1980); Boerrigter et al., *J. Phys. Chem. A* 108, 5894 (2004) (MONTY); Anderson et
  al., *Nature* 544, 456 (2017) (CrystalGrower); Pagola et al., *Nature* 404, 307 (2000)
  (estructura de β-hematina); Solomonov et al., *J. Am. Chem. Soc.* 129, 2615 (2007)
  (morfología y quinolinas); Olafson et al., *PNAS* 112, 4946 (2015) (AFM de (100));
  Hollander et al., *J. Phys. Chem. B* 107, 5680 (2003) (grafos de las grasas). La
  lista completa está en el §10 del plan.
