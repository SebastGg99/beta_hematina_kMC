Una aclaración antes: esa reproducción no se hizo en esta conversación, sino en las sesiones del 24 y 25 de noviembre sobre el repositorio `~/beta_hematina_kMC`. No conservo memoria directa de esas sesiones. Lo que sigue lo reconstruyo de `VALIDACION_MONTY.md` y de `PLAN_3DkMC.md` §11, que registran el plan, las decisiones y los números.

## La idea general

El objetivo era comprobar que el kMC del proyecto reproduce las curvas de **fracción de adhesión S(Δμ)** por cara que publicó MONTY (Boerrigter et al. 2004, Figs. 2–4) para tres grasas: β-16.16.16, β′-10.12.10 y β′-16.16.14. Son el caso de prueba publicado de un kMC sobre un grafo cristalino general, que es el tipo de modelo que el proyecto necesita para la β-hematina.

El plan tuvo ocho bloques, en este orden:
1. entender el artículo y traducirlo al modelo;
2. construir lo que faltaba sin tocar lo ya validado;
3. probar el motor con física conocida antes de usar datos reales;
4. conseguir y verificar los datos de entrada;
5. digitalizar la referencia;
6. fijar los criterios de aceptación antes de correr;
7. correr los barridos;
8. comparar y documentar lo que no cuadra.

### 1. Leer el artículo y traducirlo al modelo existente

Se recorrió el artículo sección por sección y, para cada pieza, se buscó su equivalente en el modelo:

- **Tasas.**
  - MONTY reparte el balance energético de cada evento entre la unión y el despegue con dos parámetros, λ1 y λ2.
  - Sin interacción con la fase madre, que es lo que usó en las grasas, sus probabilidades se reducen a k⁺ ∝ exp[(1−λ2)Δμ + λ1x] y k⁻ ∝ exp[−λ2Δμ − (1−λ1)x]. Aquí x es la energía de enlace del sitio relativa a la de un *kink*.
  - El cociente k⁺/k⁻ = exp(Δμ + x) no depende de λ: es el balance detallado.
  - Es la misma familia de tasas que el proyecto ya tenía, así que se reutilizó lo ya validado. MONTY usó λ1 = λ2 = ½ en todas las grasas.
- **Energía de referencia.** La energía de una unidad de crecimiento (GU) en posición de *kink* es la mitad de la suma de sus enlaces: E_cr = Σφ/Z.
- **Algoritmo.** Usa BKL (*n-fold way*), sin rechazos. S solo cuenta eventos, así que la elección del paso de tiempo no afecta a las curvas.
- **Regla de vecindad (STS).** En una estructura general no se puede usar la condición SOS, porque la "altura" no está definida. En su lugar, MONTY:
  - exige que una GU se una formando al menos un enlace;
  - permite inclusiones;
  - prohíbe despegar una GU totalmente enlazada.
- **Celda de capa.** Para simular la cara (hkl), MONTY cambia de celda:
  - el eje de crecimiento queda paralelo al vector recíproco de (hkl);
  - el contorno es periódico en el plano de la cara;
  - el volumen se conserva y los ángulos quedan lo más cerca posible de 90°.
- **Medidas.** Son S = (N_growth − N_etch)/N_growth y la velocidad R de la cara, medidas en una etapa de muestreo después de un equilibrado.
- **Protocolos.** Superficie de 40 × 40 o 50 × 50 celdas, número de eventos de equilibrado y de muestreo, T = 313 o 300 K, y Δμ en kcal/mol.

También se anotó lo que el artículo **no da**: ni las energías de enlace ni las posiciones de las moléculas. Para eso remite a Hollander et al.

### 2. Diagnosticar qué faltaba y construirlo aparte

Al comparar MONTY con el código que ya había salieron dos diferencias de fondo:
- MONTY simula **una sola cara periódica** (*slab*); el modelo previo simula un cristal finito que crece por todas sus caras.
- Las grasas tienen **varias moléculas por celda** (Z = 2 y 8); el grafo previo solo admitía una.

El motor anterior tiene trayectorias congeladas por tests. Por eso todo se construyó como módulos nuevos, sin modificar nada de lo previo:
- **Un grafo cristalino con base.** Se arma a partir de las moléculas independientes y de las operaciones de simetría del grupo espacial. Si un enlace transcrito apunta a un lugar donde no hay molécula, da error; así se detecta un índice mal copiado.
- **La celda de capa.** Se construye como una base entera del mismo volumen que la celda original y se reduce para que sea lo más ortogonal posible.
- **La superficie inicial.** Es el corte plano de menor energía de corte; el equilibrado relaja lo demás.
- **El motor de superficie.**
  - El entorno de cada sitio se codifica como una máscara de bits que dice qué enlaces están formados. Es la tabla de consulta de MONTY.
  - Los sitios con el mismo código, la misma subred y el mismo tipo de evento tienen la misma tasa y forman una clase.
  - El *n-fold way* elige primero la clase, ponderada por su peso, y luego un miembro al azar.
  - La caja crece hacia arriba al crecer y hacia abajo al disolverse. El motor comprueba que sea lo bastante grande para que las imágenes periódicas no se pisen.

### 3. Parte A: probar el motor con física conocida, sin datos de las grasas

Antes de meter datos de terceros se armó una escalera de pruebas, cada una con un resultado esperado conocido de antemano:

1. **Tasas.** Las de MONTY coinciden con las del proyecto en todas las configuraciones de vecindad posibles (2187), con error cero.
2. **Equilibrio.** A Δμ = 0, S → 0. En una cara lisa decae como 1/N, porque las fluctuaciones están acotadas; en una rugosa, como 1/√N, porque la altura hace un paseo aleatorio. Se cumplió en el modelo de Kossel (cúbico simple con enlaces φ entre primeros vecinos).
3. **Simetría partícula-hueco.**
   - Con λ = ½ y las reglas STS, intercambiar ocupado ↔ vacío convierte "crecer (hkl) a +Δμ" en "disolver (−h−k−l) a −Δμ". Las dos velocidades deben ser iguales, así que es una prueba exacta de todo el motor.
   - Se cumplió con las reglas de MONTY, también en un cristal polar de juguete.
   - La regla del modelo previo (no llenar huecos cerrados) rompía la simetría. Con ese resultado, **tú decidiste el 24 de noviembre** que el motor de superficie siguiera las reglas de MONTY.
4. **Hartman-Perdok en Kossel.**
   - La cara F (001) tiene un umbral de nucleación 2D que sube con φ.
   - Las caras S (011) y K (111) crecen desde Δμ = 0, cerca del límite de *kinks* 1 − e^(−Δμ).
   - Los mapas de alturas muestran las tres etapas: superficie plana, islas aisladas y crecimiento rugoso.
5. **Energía de borde.** De ln R frente a 1/Δμ se sacaron dos estimaciones de γ, una por cada régimen de nucleación (mononuclear y *birth-and-spread*). El valor exacto de Onsager quedó entre las dos para los tres valores de φ.
6. **Slab frente a cristal finito.** El cristal finito crecía entre un 3 % y un 18 % más despacio. Al agrandar la semilla, el cociente subía hasta 0.98–0.99 con L = 48, así que la diferencia era un efecto de tamaño finito.
7. **Supercelda.** El mismo cristal descrito con dos GU por celda da las mismas curvas (diferencia ≤ 1.1 % en S = ½). Así se probó el código con base > 1 sin depender de datos externos.
8. **Caras opuestas.** En un cristal centrosimétrico coinciden. En uno polar se separan algo en S = ½, pero no en el umbral. Por eso esta prueba de MONTY comprueba más el código que la física.

### 4. Conseguir y verificar los datos de entrada

- **Búsqueda de la fuente (24 de noviembre).** No había una vía practicable:
  - los artículos de Hollander con los grafos eran de pago;
  - el repositorio institucional bloqueaba la descarga automática;
  - MONTY y sus archivos solo se obtienen con licencia académica;
  - calcular las energías con un campo de fuerzas quedaba fuera del alcance.

  Se resolvió el 25 de noviembre, cuando agregaste Hollander et al. 2003, que trae los grafos de las tres grasas.
- **Transcripción.** Se copiaron las celdas y Z (Tabla 1) y las energías de enlace (Tabla 2). La Tabla 2 se transcribió sobre la imagen de la página, porque el OCR perdía las barras de los índices y leía mal algún número.
- **Posiciones.** Solo deciden el corte inicial; la dinámica depende únicamente del grafo. Para dos de las grasas salieron de estructuras de la base de datos COD. Para β′-16.16.14 no hay estructura publicada, y se reconstruyeron con una búsqueda aleatoria compatible con la simetría y con los contactos.
- **Control independiente.** Con el grafo transcrito se calcularon las redes conexas de cada cara y su energía de unión, como hace FACELIFT. El resultado se comparó con la Tabla 3 de Hollander, que se usó solo como control y no como entrada. Coincidió dentro del 3 %, salvo una errata.
- **Discrepancias del artículo y cómo se resolvieron:**
  - Las Tablas 2 y 3 de β-16.16.16 usan otra celda que la Tabla 1. Se cambió de marco para que los índices fueran los de MONTY.
  - La Tabla 3 de esa grasa se calculó con otras energías. Se usó la Tabla 2, porque con las otras energías los grupos 1–3 se alejaban de MONTY.
  - La cara (112) de β′-16.16.14 es una errata probable de la Tabla 3.
  - El etiquetado de las moléculas de β′-10.12.10 se decidió por una frase del texto de Hollander.
- **Control extra.** La morfología de energía de unión salió con el mismo aspecto que la Fig. 1 de MONTY (placa, aguja y hexágono), aunque las caras coinciden solo en parte. No se esperaba más: aquí solo están los 4 a 12 enlaces de la tabla, y MONTY usó el campo de fuerzas completo.

### 5. Construir la referencia: digitalizar las Figs. 2–4

- Se calibraron los ejes de cada figura: las filas de píxeles de S = 0 y S = 1, la columna de Δμ = 0 y la escala en kcal/mol.
- Se leyeron los cruces de las curvas en varios niveles de S, de 0.03 a 0.9.
  - La detección de píxeles oscuros era automática, pero **la asignación a cada grupo de curvas se hizo a mano**, porque las etiquetas de texto también son oscuras.
  - Cada valor lleva una confianza (alta, media o "solo texto") y un margen de error.
- El resultado es una tabla con una fila por grupo de caras. Da Δμ en S = 0.1, 0.5 y 0.9 y el umbral que menciona el texto. Las basales quedan fuera del eje de las figuras y solo tienen el umbral del texto.
- Como control visual, se superpusieron los puntos digitalizados sobre las figuras originales.

### 6. Fijar los criterios de aceptación antes de correr

Se escribieron **antes** de los barridos, para no ajustar el criterio al resultado.
- **Obligatorios:**
  - los mismos grupos de caras;
  - el mismo orden de umbrales;
  - las caras rugosas con S > ½ por debajo de unos 2 kcal/mol;
  - las basales muy por encima;
  - las caras opuestas iguales;
  - los cocientes de umbrales que MONTY usa como medida de la forma (13:60, 12:43, 7:13 y 2:12), en el mismo orden.
- **Objetivo:** Δμ(S = ½) de cada grupo dentro de max(20 %, 1 kcal/mol).
  - Se compara en S = ½ porque es el punto mejor definido de las figuras.
  - El margen absoluto evita exigir un 20 % a umbrales cercanos a cero.

### 7. Correr los barridos

- Se usó el protocolo del artículo, con una rejilla de Δμ por grasa y una rejilla aparte para la basal.
- La semilla 1 cubrió toda la rejilla. Las semillas 2 y 3 solo la zona de subida (0.02 < S < 0.98), donde se deciden los cruces; las mesetas no aportan.
- Los barridos se podían reanudar, porque cada punto se guardaba al terminar.
- **Incidente numérico.**
  - Con energías de decenas de kT, las tasas van de 10⁻³⁵ a 10¹³.
  - Al restar una tasa enorme del acumulador de pesos (árbol de Fenwick), el total perdía precisión, y el algoritmo llegó a elegir una clase vacía.
  - Se corrigió reconstruyendo el acumulador cuando la tasa retirada supera 10⁶ veces el total, y se añadió un test. La física no cambia.
- Costo total: unas 3500 corridas y unas 38 h de CPU.

### 8. Comparar y documentar lo que no cuadra

- **Cómo se comparó.**
  - Para cada grupo, la media de Δμ(S = ½) de sus caras frente al valor digitalizado.
  - También la dispersión dentro del grupo, para detectar grupos que cumplen de media pero están partidos.
  - Además, el orden de los grupos por pares y los cocientes de umbrales.
- **Resultado.** Los **19 grupos** quedan dentro de la tolerancia y el orden coincide en las tres grasas. En β-16.16.16, los grupos grandes coinciden a 0.1 kcal/mol y las caras opuestas a 0.03 kcal/mol.
- **Dos discrepancias reales**, que no son ruido (la dispersión entre semillas es mucho menor):
  - la basal (002) de β′-10.12.10 sale un 10 % baja (41.4 frente a 46.1 kcal/mol);
  - en β′-16.16.14, las caras (111), (112) y (113) salen junto a (110), cuando MONTY las agrupa con (1-14). Por eso el criterio "mismos grupos" se cumple solo en parte.

  La causa no está resuelta. La hipótesis es que MONTY usó otras energías u otro grafo.
- **Pendiente:**
  - no se ha comprobado el "tejado" que MONTY describe en (2-1-3) y (2-1-2), aunque los mapas de alturas están guardados;
  - queda sin comprobar un supuesto del motor que solo importaría con moléculas no equivalentes de distinta energía, lo que no ocurre en las tres grasas.

**Al citarlo en la defensa o en el anteproyecto:** este trabajo valida la **metodología** del motor de grafo cristalino. La β-hematina solo aparece como grafo de prueba, con energías provisionales, así que nada de esto es un resultado sobre la β-hematina.

El detalle completo, con todos los números, está en `~/beta_hematina_kMC/VALIDACION_MONTY.md`.
