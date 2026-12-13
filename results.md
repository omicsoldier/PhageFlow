# PhageFlow — Fase 2: resultados en muestras reales

Registro de hallazgos al aplicar el pipeline completo sobre reads Illumina
reales, muestra por muestra. Documento vivo: se actualiza conforme avanza cada
muestra.

- **Pipeline**: PhageFlow v1.0.0 (con rescate por defecto — PR #52 — y anotación
  Pharokka silenciosa en fragmentos — PR #53)
- **Máquina de cómputo**: victus (conda env `phageflow`)
- **Inicio fase 2**: 2026-12-09
- **Modo de trabajo**: ejecución en victus, hallazgos registrados aquí.

> Nota: este repositorio es público. Los hallazgos de muestras reales se
> registran aquí por decisión explícita del equipo.

---

## Entorno y bases de datos

Verificado en victus (bases de datos bajo `~/phageflow_databases`,
config en `~/.config/phageflow/config.yaml`).

| Base de datos | Estado | Versión / nota |
|---|---|---|
| CheckV | ✅ instalada | checkv-db-v1.5 |
| geNomad | ✅ instalada | — |
| Pharokka | ✅ instalada | DB v1.8.0 (`all_phrogs.h3m` + `phrogs_profile_db` + CARD + VFDB) |
| taxmyPHAGE | ✅ instalada | — (opcional, Módulo 10) |
| dbAPIS | ✅ instalada | `dbAPIS.hmm` (opcional, Módulo 11) |
| PhaStyle | ✅ instalada | repo + modelo local (opcional, Módulo 09) |
| Kraken2 | ✅ instalada | **Standard-16** (capada 16 GB, release 20261022; archaea+bacteria+viral+plasmid+human, +Bracken) en `~/phageflow_databases/k2_db` |
| RBP HMMs (PhageRBPdetect) | ⬜ opcional | instalar con `phageflow download-databases --phagerbpdetect` (Módulo 12; usa hmmsearch, ya instalado) |

**Notas de entorno**
- Kraken2 ya instalada: habilita el modo host-removal Kraken2 y el diagnóstico de
  contaminación Nivel A (advisory). En preparaciones de fago purificado es
  esperable `>80 %` de reads *unclassified* (los reads de fago no están en la DB
  bacteriana → se retienen); es comportamiento normal, no un fallo.
- La clave `phold:` del config es obsoleta (Phold fue removido del pipeline); se
  ignora, no requiere acción.

---

## Referencias de hospedador

| Grupo | Especie | Accesiones NCBI (host-removal bwa-mem2) |
|---|---|---|
| UCE | *Klebsiella pneumoniae* ST258 | GCF_000598005.1 (NJST258_1), GCF_000597905.1 (NJST258_2), GCF_000240185.1 (HS11286) |
| UISEK MRSA | *Staphylococcus aureus* | GCF_000013465.1 (USA300_FPR3757), GCF_000009645.1 (N315) |
| UISEK *E. faecalis* | *Enterococcus faecalis* | GCF_000007785.1 (V583), GCF_000172575.2 (OG1RF) |

Todas "Complete Genome" verificadas en NCBI datasets.

---

## Plan de ejecución

1. **UCE 01–04** con host ST258 (bwa-mem2 por accesiones) — en re-corrida con el
   pipeline nuevo (rescate por defecto + fix Pharokka).
2. **UCE 01–04** en modo **Kraken2** (sin accesiones) — control del modo
   host-removal alternativo.
3. **UISEK 01–04** (MRSA / *E. faecalis*).

> Estado: UCE 01–04 (bwa-mem2 + Kraken2) y UISEK 01–04 capturadas con métricas
> reales. Serie fase 2 completa.

---

## Muestras

### UCE 01 — host ST258  ·  comparación bwa-mem2 vs Kraken2

Re-corrida fresca con el pipeline actual, ejecutando los **dos modos de
host-removal** sobre la misma muestra para compararlos directamente.

- **Clase de recuperación**: genoma **completo** (100% completitud, topología
  DTR), género *Taipeivirus* (*Ackermannviridae*), estilo de vida lítico. Un
  único candidato: `uce01_001`, 157,511 bp.

| Métrica | bwa-mem2 (3 accesiones ST258) | Kraken2 (`k2_db`) |
|---|---|---|
| Reads tras host-removal | 297,175 · phage 98.96% · host 1.04% | 300,286 · phage 100% · host 0% |
| Host removido | 3,111 reads (+423 singletons) | 0 reads |
| Composición de reads (PR #58) | — | viral 0.00% · bacteriana 0.00% · unclassified 99.96% |
| Nivel A (contaminación) | 0.0% bacteriana — OK | n/a (no mapea a host) |
| Contigs ensamblados | 10 (7 baja cob.; mediana 4×) | 30 (27 baja cob.; mediana 2×) |
| Contigs virales (Mód 05) | 2 (20.0%) | 2 (6.7%) |
| Candidato final | uce01_001 · 157,511 bp · 100% | uce01_001 · 157,511 bp · 100% |
| Profundidad / breadth / CV | 265× / 100% / 0.13 | 267× / 100% / 0.13 |
| Contenido génico | 241 CDS · 83 anot · 7 def · 1 anti-def · 9 RBP | idéntico |
| graph-circular (rescate) | 1 | 2 |

**Hallazgos:**

- **El genoma recuperado es idéntico por ambas rutas** → resultado robusto al
  modo de host-removal (misma longitud, completitud, cobertura, topología,
  taxonomía y contenido génico).
- **La remoción de host sí difiere, por sensibilidad del método (no por la DB)**:
  bwa-mem2 elimina 1.04% de host mapeando a las referencias ST258 y confirma
  limpieza (Nivel A = 0.0%). **Kraken2 removió ~0%**: la librería es ~99% fago
  novel (*Taipeivirus*, ausente de RefSeq viral) que correctamente queda
  *unclassified* (99.96%), y el ≤1% de host residual no se clasifica con confianza
  contra la DB general. El `k2_db` es una **Standard-16** (capada a 16 GB) que
  **sí contiene bacterias** (93% del DB, incl. *K. pneumoniae*) — la clasificación
  por k-mers es simplemente menos sensible para remover host que el mapeo de
  bwa-mem2 a las cepas exactas.
- **Consecuencia**: los reads de host no removidos en modo Kraken2 generaron 3×
  más contigs (30 vs 10) y más artefactos de baja cobertura, pero el filtrado
  posterior (geNomad + dereplicación CheckV) los descartó; el candidato final no
  se contaminó.
- **Modo recomendado para UCE**: **bwa-mem2 por accesiones** (host conocido →
  mapeo a cepa, más sensible). Kraken2 aquí es prácticamente un no-op para
  host-removal y solo añade ruido de ensamblaje; se reserva para muestras
  metagenómicas / de host desconocido, donde su DB general (Standard-16) y el
  perfil de composición sí aportan.

### UCE 02 — host ST258

- **Modo host-removal**: bwa-mem2 (accesiones ST258). Host conocido → no se corre
  Kraken2 (política acordada).
- **Clase de recuperación**: genoma **completo** (100% completitud, topología DTR),
  género *Taipeivirus* (*Ackermannviridae*), lítico. Candidato único `uce02_001`,
  157,511 bp.
- **Métricas**: QC 317,216 → 260,442 reads (82.1%); host-removal 98.93% fago /
  1.07% host (Nivel A 0.0%); ensamblaje 9 contigs (N50 157,417 bp); `uce02_001` a
  232×, breadth 100%, CV 0.14; 241 CDS (83 anotados), 7 sistemas de defensa, 1
  anti-defensa, 9 RBP, 0 depolimerasa, 0 AMR / virulencia.
- **Rescate**: graph-circular 1, 2 DTR, 1 grupo de reconciliación.
- **Idéntico a uce01** en longitud, contenido génico y taxonomía → mismo fago.

### UCE 03 — host ST258

- **Modo host-removal**: bwa-mem2 (accesiones ST258). Host conocido → sin Kraken2.
- **Clase de recuperación**: genoma **completo** (100% completitud, topología DTR),
  género *Taipeivirus*, lítico. Candidato único `uce03_001`, 157,511 bp.
- **Métricas**: QC 258,058 → 230,406 reads (89.3%); host-removal 98.98% fago /
  1.02% host (Nivel A 0.0%); ensamblaje 7 contigs (N50 157,395 bp); `uce03_001` a
  204×, breadth 100%, CV 0.14; 241 CDS (84 anotados), 7 sistemas de defensa, 1
  anti-defensa, 10 RBP, 0 depolimerasa, 0 AMR / virulencia.
- **Rescate**: graph-circular 1, 1 DTR, 1 grupo de reconciliación.
- **Idéntico a uce01/02** (mismo fago); diferencias mínimas de gene-calling
  (84 vs 83 CDS anotados; 10 vs 9 RBP) por rotación del ensamblaje.

### UCE 04 — host ST258 (fragmentada)

- **Modo host-removal**: bwa-mem2 (accesiones ST258). Host-removal **limpio**
  (QC 349,310 → 313,444; host-removal 313,444 → 309,632 = 98.78% fago / 1.22%
  host, Nivel A 0.0%) → la fragmentación **no es por host**.
- **Clase de recuperación**: **fragmentada** — ensamblaje de **492 contigs**
  (N50 6,329 bp; total 1.05 Mb ≈ 6.7× un genoma de 158 kb), 5 candidatos (todos
  `large-nd`, completitud 13–39%), lytic, familia *Ackermannviridae*.
- **Reconciliación de fragmentos (Módulo 13)**: 2 genomas reconstruidos —
  **G1** = 3 fragmentos → completitud combinada **95.8%** @ ~249×
  (uce04_001/002/003); **G2** = 2 fragmentos → 26.9% @ ~23× (uce04_004/005).
- **Rescate**: graph-circular 0, 0 DTR, 13 grupos de reconciliación — la señal
  esperada de un ensamblaje fragmentado.
- **Es el mismo fago que uce01–03**, roto en fragmentos por repeticiones que los
  reads cortos no cruzan. Cierre recomendado: secuenciación long-read / híbrida.

### UCE 04 (Kraken2) — diagnóstico de composición

- **Modo host-removal**: Kraken2 (Standard-16, sin accesiones).
- **Composición de reads**: `Viruses 0.00% · Bacteria 0.00% · unclassified 99.97%`
  (12 taxIDs virales / 54 reads virales). **Sin señal de contaminación bacteriana.**
- **Ensamblaje igualmente fragmentado**: 501 contigs, 1.08 Mb — prácticamente
  idéntico al modo bwa-mem2 (492 contigs, 1.05 Mb), con la **misma reconciliación**
  de fragmentos (G1 = 3 fragmentos → 95.7% @ ~251×; G2 = 2 fragmentos → 26.9% @ ~23×).
- **Conclusión del diagnóstico**: la fragmentación es **independiente del modo de
  host-removal** y **no se debe a contaminación** (ni host ST258 ni otra bacteria —
  un contaminante bacteriano abundante habría aparecido en Standard-16). Es
  **intrínseca a los reads/ensamblaje**: repeticiones que los reads cortos no cruzan,
  con cientos de contigs virales de baja cobertura (posible microdiversidad
  intra-muestra del fago). **Cierre recomendado: long-read / híbrido**, no un cambio
  de host-removal ni de DB.
- **Confirmación operativa de la DB**: Kraken2 asignó 12 taxIDs virales → el dominio
  viral está presente en la Standard-16 (no aparece en el `inspect` resumido por ser
  <0.6% del total).

### UISEK 01 — MRSA

- **Modo host-removal**: bwa-mem2 (accesiones MRSA: GCF_000013465.1,
  GCF_000009645.1). Limpio: QC 1,566,728 → 1,407,080; host-removal 97.90% fago /
  2.10% host (Nivel A 0.0%). Muestra WGS real (1.4 M reads, 605 contigs).
- **3 fagos distintos** (3 géneros; Módulo 13: 3 grupos species-level, 0 redundantes):
  - `uisek01_001` — **Rosenblumvirus**, 17.3 kb, clase **completo** (100%, ITR);
    lítico *incierto* (PhaStyle 0.69, bajo el umbral 0.7); 11/20 CDS; 0 AMR/vir/def.
  - `uisek01_002` — **Silviavirus** (*Herelleviridae*), 90.0 kb, clase **parcial**
    (66%); lítico (0.89); 51/143 CDS; 3 defensa, 1 anti-defensa, 4 RBP.
  - `uisek01_003` — novel/unclassified, 20.1 kb, clase **parcial** (53%);
    **temperado** (PhaStyle 0.88); 19/27 CDS; 1 anti-defensa.
- **Código genético 15 (CrAss-like)** detectado y propagado a Pharokka — el
  pipeline se adapta a la recodificación TAG→Gln.
- 0 AMR / virulencia en los 3 candidatos.
- **Rescate**: ITR en 1 contig, graph-circular 0, 38 grupos de reconciliación.

### UISEK 02 — *E. faecalis*

- **Modo host-removal**: bwa-mem2 (accesiones *E. faecalis*: GCF_000007785.1 V583,
  GCF_000172575.2 OG1RF). Limpio: QC 1,922,380 → 1,318,630 reads (pass 68.6%,
  bajo el umbral 75% → se marca para revisar calidad de entrada; Q20 99.2%,
  Q30 98.8%, GC 50.2%); host-removal 1,311,695 reads = **99.47% fago / 0.53% host**
  (Nivel A 0.2% bacteriana — OK).
- **Clase de recuperación**: genoma **completo** — un **Inovirus filamentoso**
  (*Inoviridae*, género novel), ~6.5 kb, 100% completitud, topología DTR, estilo
  de vida **crónico** (coherente con la biología de *Inoviridae*: extrusión
  filamentosa sin lisis; PhaStyle marca lítico 0.86–0.88 pero integrasa = NO y el
  módulo lo clasifica crónico).
- **Candidatos → 1 genoma (decisión documentada)**: el Módulo 06 emitió 2
  candidatos `annotation_ready` (6538 bp cada uno), que son la reconstrucción del
  **mismo genoma** por los dos ensambladores — `uisek02_001` = `SPAdes|NODE_64`,
  `uisek02_002` = `MEGAHIT|k127_268`. Comparación directa:
  - **skani ANI = 100.00%**, fracción alineada 100% / 100% en ambos sentidos.
  - **blastn**: 100% identidad, 0 mismatches, cobertura total (en 2 HSPs que
    envuelven el origen en hebra opuesta → firma de **genoma circular rotado**).
  - En la primera corrida la dereplicación del Módulo 06 no los fusionó: su
    chequeo de contención evaluaba la cobertura por bloque de alineamiento, y un
    circular rotado/invertido se parte en ≥2 bloques (p. ej. 74% + 28%), cada uno
    bajo el umbral. El Módulo 13 (blastn/ANI) sí los reconoció como 1 grupo de
    especie (representante = `uisek02_001`).
  - **Corregido en el pipeline (PR #71):** el Módulo 06 ahora derreplica por ANI
    con skani/Pyskani (criterio MIUViG: ANI ≥95%, fracción alineada ≥85%), que es
    invariante a rotación/hebra, y el fallback minimap2 suma la cobertura entre
    bloques. La re-corrida con `--force` colapsó `2 → 1 candidato` de forma
    automática: solo `uisek02_001` pasó a anotación y el Módulo 13 ya no tiene par
    redundante que comparar.
  - **Decisión: se reporta 1 Inovirus (`uisek02_001`, SPAdes); `uisek02_002` es su
    duplicado idéntico (MEGAHIT) y queda descartado automáticamente.** `001` es el
    representante por completitud/longitud (dRep-style) y por anotación
    marginalmente mayor (13 vs 12 CDS). PhaStyle lítico 0.88, integrasa
    NO → crónico. (Nota: en el representante aparece un aviso informativo
    `CV=1.75 (>1.5) — profundidad despareja`, esperable en *Inoviridae* por
    replicación en círculo rodante; no afecta la decisión.)
- **Ensamblaje**: 263 contigs (N50 166,846 bp; mayor 516,795 bp; total 7.55 Mb —
  casi todo contig no-viral descartado por geNomad); mediana de cobertura 18×,
  2 contigs ultra-alta cobertura (posibles concatémeros), CheckV retuvo 3 virales.
- **Taxonomía**: familia *Inoviridae* por geNomad (taxmyPHAGE no resolvió género/
  especie → novel_genus).
- 0 AMR / virulencia / anti-defensa / RBP / depolimerasa en ambos candidatos.
- **Rescate**: 26 moléculas de 263 contigs (5 completas, 3 circulares); 16 DTR,
  1 ITR; 4 grupos de reconciliación.
- **Recomendación**: confirmar por microscopía/host-range el fenotipo crónico
  filamentoso. Para análisis posteriores / cóctel, usar solo `uisek02_001`.

### UISEK 03 — MRSA

- **Modo host-removal**: bwa-mem2 (accesiones MRSA: GCF_000013465.1
  USA300_FPR3757, GCF_000009645.1 N315). Limpio: QC 1,693,872 → 1,167,248 reads
  (pass 68.9%, bajo el umbral 75% → se marca para revisar calidad; Q20 98.9%,
  Q30 98.5%, GC 46.3%); host-removal 1,162,372 reads = **99.58% fago / 0.42%
  host** (Nivel A 0.2% bacteriana — OK). Muestra WGS real (1.17 M reads, 981
  contigs NR).
- **Comunidad de fagos diversa — 6 candidatos → ~5 genomas distintos.** El
  Módulo 13 los separa en **6 grupos species-level** (similitud máxima entre
  grupos **2.1%** → fagos genuinamente distintos, no redundantes), pero la
  reconciliación de fragmentos une `uisek03_004` + `uisek03_006` como **2
  fragmentos no solapados de un mismo genoma ~139 kb** (*Herelleviridae*,
  completitud combinada 69.7% @ ~10×):
  - `uisek03_001` — novel/unclassified, **193.2 kb**, clase **completo** (100%);
    **temperado** (PhaStyle 0.77, integrasa YES); 79/289 CDS; 4 defensa, 1
    anti-defensa, **6 RBP + 1 depolimerasa** (único con depol).
  - `uisek03_002` — novel/unclassified, 66.2 kb, clase **completo** (100%);
    temperado (0.74, integrasa YES); 31/88 CDS; 2 defensa, 3 anti-defensa, 1 RBP.
  - `uisek03_003` — novel/unclassified, 44.7 kb, clase **high-quality** (100%);
    temperado (0.83, integrasa YES); 32/95 CDS; 2 defensa, 1 anti-defensa, 2 RBP.
  - `uisek03_005` — novel/unclassified, 23.2 kb, clase **parcial** (37%);
    temperado (0.75, integrasa NO); 18/34 CDS; 2 defensa; **6 RBP**.
  - **Genoma *Herelleviridae* fragmentado** (`uisek03_004` + `uisek03_006`): 004
    = 73.5 kb parcial (53%), lítico (0.90), 43/146 CDS, 6 tRNA, 4 defensa, 2 RBP;
    006 = 23.8 kb (17%), lítico (0.99), 6/43 CDS. Combinados ≈ 139 kb (69.7%).
- **Código genético 15 (CrAss-like)** detectado y propagado a Pharokka.
- **0 AMR / 0 virulencia** en los 6 candidatos.
- **RBP con PhageRBPdetect (Módulo 12)**: con los perfiles HMM activados, la
  detección de RBP subió en 3/6 candidatos respecto a solo-Pharokka — 001 4→**6**,
  002 0→**1**, 003 1→**2** (004/005/006 sin cambio). Los HMM recuperaron RBPs que
  los PHROG habían dejado como hipotéticos; evidencia ortogonal, sin dependencias
  nuevas (reutiliza hmmsearch del Módulo 11).
- **Taxonomía**: todos novel_genus; 004 y 006 a familia *Herelleviridae* por
  geNomad (taxmyPHAGE no resolvió).
- **Rescate**: 517 moléculas de 981 contigs (6 completas, 4 circulares); 25 DTR,
  2 ITR, 10 graph-circular; 60 grupos de reconciliación.
- **Observación de ensamblaje**: grande y fragmentado (981 contigs, 13.8 Mb;
  mediana 4×, 517 contigs <5×) → señal de **mezcla de varios fagos a baja
  cobertura**. El Módulo 06 avisó 4 candidatos *Caudoviricetes* que suman 327 kb
  (posibles fragmentos redundantes), pero la dereplicación ANI **no** los fusionó
  porque no solapan (fagos distintos / fragmentos no solapados) — coherente con
  la similitud 2.1% del Módulo 13.
- **Recomendación**: para un cóctel, usar un representante por genoma (001, 002,
  003, 005 y el *Herelleviridae* 004/006 como uno solo); cerrar el genoma
  *Herelleviridae* fragmentado por long-read/híbrido; confirmar el fenotipo de
  los temperados (001/002/003, con integrasa) antes de cualquier uso.

### UISEK 04 — *E. faecalis*

- **Modo host-removal**: bwa-mem2 (accesiones *E. faecalis*: GCF_000007785.1
  V583, GCF_000172575.2 OG1RF). Limpio: QC 1,570,796 → 1,167,778 reads (pass
  74.3%, apenas bajo el umbral 75% → se marca para revisar; Q20 99.1%, Q30
  98.7%, GC 50.0%); host-removal 1,155,141 reads = **98.92% fago / 1.08% host**
  (Nivel A 0.3% — OK). Muestra WGS real (1.17 M reads, 1,025 contigs NR).
- **3 fagos distintos (4 candidatos).** El Módulo 13 agrupa en **3 grupos
  species-level** (similitud máxima entre grupos distintos **0.2%**): `uisek04_002`
  ≡ `uisek04_003` son el **mismo Inovirus** (**ANI 100%**, 1 redundante):
  - `uisek04_001` — novel/unclassified, 41.0 kb, clase **completo** (100%, DTR);
    **temperado** (PhaStyle 0.88, integrasa YES); 36/76 CDS (47%); 2 defensa, 3
    anti-defensa, 1 RBP.
  - **Inovirus** (`uisek04_002` ≡ `uisek04_003`) — *Inoviridae* novel, 6.5 kb,
    clase **completo** (100%, DTR); **crónico** (PhaStyle marca lítico 0.83/0.90
    pero integrasa NO + familia *Inoviridae* → crónico); 9–10/13 CDS; 0 defensa /
    anti-defensa / RBP. Par idéntico (reconstrucción por los dos ensambladores).
  - `uisek04_004` — novel/unclassified, 67.7 kb, clase **high-quality** (100%);
    temperado (0.87, integrasa YES); 39/104 CDS (37%); 3 defensa, 1 anti-defensa,
    1 RBP.
- **Código genético 15 (CrAss-like)** detectado y propagado a Pharokka.
- **0 AMR / 0 virulencia** en los 4 candidatos.
- **Taxonomía**: todos novel_genus; 002/003 a familia *Inoviridae* por geNomad
  (taxmyPHAGE no resolvió). Familia dominante en viral-ID: *Straboviridae*.
- **Rescate**: 747 moléculas de 1,025 contigs (5 completas, 3 circulares); 17
  DTR, 3 ITR, 7 graph-circular; 68 grupos de reconciliación.
- **Dereplicación — nota metodológica (limitación detectada y corregida):** en la
  corrida original el Módulo 06 colapsó 1 par redundante por ANI (5 → 4), **pero
  el par de Inovirus idénticos 002/003 (6.5 kb, ANI 100%) NO lo fusionó ahí** —
  solo lo detectó el Módulo 13 (blastn). Causa raíz: con pyskani disponible, el
  Módulo 06 enruta **todos** los genomas por skani, y skani submuestrea marcadores
  en genomas pequeños (<~10–20 kb), de modo que para el Inovirus no reporta
  fracción alineada suficiente y el par no se agrupa. El camino para genomas
  pequeños (minimap2/blastn, que sí maneja esto) quedaba puenteado cuando skani
  corría. **Corregido (PR #77, ver Bitácora):** tras skani se añade una pasada
  minimap2 sobre los genomas `< _SMALL_GENOME_THRESH` (20 kb) y se unen los
  clusters de forma monótona. **Validado en re-run** (`--from-module quality
  --force`): el Módulo 06 ahora reporta `+ small-genome minimap2 pass (2 genome(s)
  <20 kb)` y colapsa **5 → 3** (el Módulo 13 queda con **0 redundantes**). En el
  re-run los candidatos se renumeran a 3 (001 = 41 kb, 002 = Inovirus 6.5 kb
  representante, 003 = 67.7 kb); los números 001/002≡003/004 de arriba son de la
  corrida original.
- **Observación de ensamblaje**: grande y fragmentado (1,025 contigs, 7.9 Mb;
  mediana 2.5×, 788 contigs <5×) → mezcla de varios fagos a baja cobertura,
  coherente con 3 genomas completos recuperados sobre un fondo ruidoso.
- **Recomendación**: para un cóctel, usar 001, el Inovirus (002/003 como uno) y
  004; confirmar el fenotipo de los temperados (001/004, con integrasa) y del
  crónico (Inovirus) antes de cualquier uso. (El Inovirus de 6.5 kb es análogo al
  de uisek02 — ambos *E. faecalis*; confirmar si es el mismo con ANI entre
  muestras.)

---

## Síntesis UCE

- **Las cuatro muestras UCE son el mismo fago**: mismo genoma de ~157.5 kb, género
  ***Taipeivirus*** (*Ackermannviridae*), lítico, con contenido génico equivalente
  entre uce01–03 (diferencias mínimas de gene-calling por rotación del ensamblaje).
- **Recuperación completa en uce01, uce02 y uce03** (100 % completitud, topología
  DTR, genoma cerrado — graph-circular=1 en las tres).
- **uce04 recupera el mismo fago pero fragmentado** (no es diversidad biológica):
  la reconciliación de fragmentos (Módulo 13) reconstruye G1 = 95.7–95.8 % de un
  genoma de ~158 kb a partir de 3 fragmentos. La fragmentación es **intrínseca al
  ensamblaje de esa muestra e independiente del modo de host-removal**: bwa-mem2 y
  Kraken2 dan el mismo resultado (≈492 vs 501 contigs, misma reconciliación G1/G2)
  y la composición Kraken2 descarta contaminación (0 % bacteriana). Cierre
  recomendado: **long-read / híbrido**.

---

## Síntesis UISEK

A diferencia de UCE (una sola especie de fago por muestra), las muestras UISEK
son **lisados multi-fago**: cada una recupera varios genomas distintos.

| Muestra | Host | Genomas distintos | Destacados |
|---|---|---|---|
| UISEK 01 | MRSA | 3 (3 géneros) | *Rosenblumvirus* completo; *Silviavirus* (*Herelleviridae*) parcial; novel temperado |
| UISEK 02 | *E. faecalis* | 1 | **Inovirus** 6.5 kb crónico (2 candidatos → 1 por dereplicación ANI) |
| UISEK 03 | MRSA | ~5 (6 candidatos) | 4 novel + 1 *Herelleviridae* fragmentado (004+006); +RBP por PhageRBPdetect |
| UISEK 04 | *E. faecalis* | 3 (4 candidatos) | novel 41 kb temperado; **Inovirus** 6.5 kb crónico (002≡003); novel 67.7 kb |

- **Recurrencia del Inovirus de *E. faecalis*** (6.5 kb, crónico) en uisek02 y
  uisek04 → confirmar con ANI entre muestras si es la misma especie.
- **Todos los candidatos UISEK: 0 AMR / 0 virulencia.**
- **Fenotipo a confirmar experimentalmente**: varios temperados (con integrasa) y
  los Inovirus crónicos — relevante antes de cualquier uso posterior.

---

## Datasets SRA públicos (metagenomas intestinales)

Series de prueba descargadas de SRA (viromas intestinales humanos) usadas para
desarrollar y validar el **modo metagenoma** del pipeline: sin host conocido →
host-removal **Kraken2** (sin accesiones), cobertura de recrutamiento solo
breadth sobre submuestra, y las mejoras de salida (anotación paralela, bundle
por tier, nombres `{id}-{taxon}`, provenance en `final/`). A diferencia de
UCE/UISEK (aislados), aquí se esperan **decenas de fagos distintos** por muestra.

### ds5 — SRR22410878 (viroma, Kraken2)

- **Host-removal**: Kraken2 (sin accesiones) → `unclassified 100%`, 198,039 read
  pairs retenidos (phage=100% / host=0%). Metagenoma inferido correctamente.
- **Métricas**: QC 422,686 → 396,080 reads (93.7%; Q20/Q30 100%, GC 46.8%);
  ensamblaje **28,765 contigs NR** (N50 608 bp, largest 95.8 kb) — fragmentado,
  esperable en viroma; viral-ID **526 contigs virales** (1.8%); **código 15
  (CrAss-like)** detectado y propagado a Pharokka.
- **9 candidatos** (complete=3, HQ=1, MQ=1, large-ND=4; 10 drafts, 7
  dereplicados, 500 descartados). Todos **novel** (taxonomía Unknown):
  - `ds5_001` 95.8 kb complete DTR **lítico**; `ds5_002` 70.5 kb complete DTR
    temperado (3 defensa, 1 TA, 1 anti-defensa); `ds5_003` 42.6 kb complete DTR
    temperado (1 defensa, 3 anti-defensa); `ds5_004` 59 kb HQ temperado;
    `ds5_005` 53.4 kb MQ lítico; `ds5_006`–`009` large-ND.
- **Reconciliación (Módulo 13)**: 9 distintos; **G1 = 3 fragmentos**
  (`ds5_005`+`ds5_007`+`ds5_009`) de un genoma **~103 kb**, completitud combinada
  **97.5%** @ ~87× → un solo fago roto en fragmentos (no 3 fagos).
- **0 AMR / 0 virulencia** en los 9.
- **Uso como baseline de rendimiento**: anotación serial **~17 min** → paralela
  (3-way) **~12.5 min**, con **conteos de CDS idénticos** candidato por candidato
  (validación del refactor de paralelización, PR #89).

### ds4 — SRR4295175 (viroma profundo, Kraken2)

- **Host-removal**: Kraken2 (sin accesiones) → `unclassified 100%`, 3,092,367
  read pairs retenidos (phage=100% / host=0%).
- **Métricas**: QC 7,122,940 → 6,184,734 reads (86.8%; PE300, 1.63 Gbp, GC 37.4%);
  ensamblaje **11,596 contigs NR** (N50 3,386 bp, largest 188.9 kb); viral-ID
  **1,648 contigs virales** (14.2%); **código 15 (CrAss-like)** propagado.
- **73 candidatos** (complete=25, HQ=23, MQ=21, large-ND=4; 65 drafts, 50
  dereplicados, 1,460 descartados). **Primer dataset con taxones asignados**:
  *Fahrevirus* (`ds4_002`), *Kehishuvirus* (`004`), *Jahgtovirus* (`005`),
  *Endlipuvirus intestinihominis* (`006`), *Microviridae* (`025`/`037`/`047`);
  el resto novel. Varios genomas completos grandes (`ds4_001` 188.9 kb DTR).
- **Reconciliación (Módulo 13)**: 73 distintos, 0 redundantes; **2 genomas
  fragmentados** — **G1 = 16 fragmentos** de ~45 kb y **G2 = 4 fragmentos** de
  ~21 kb. ⚠️ Ambos con **completitud combinada >100%** (G1 958.8%, G2 295.3%):
  señal de **solapamiento o cepas mezcladas** en el grupo, no un único genoma
  limpio — limitación a tener en cuenta al interpretar los grupos de este viroma.
- **0 AMR / 0 virulencia** en los 73; varios con defensa / anti-defensa / TA.
- **Rescate**: 9,323 moléculas de 11,596 contigs (8 completas, 7 circulares);
  1,243 grupos de reconciliación.
- **Uso**: primer viroma que ejercita a fondo el modo resumen (73 candidatos >
  umbral 12 → heartbeat en Módulo 07, ~1h35m paralelo), el bundle por tier y los
  nombres con taxón real (`ds4_002-Fahrevirus`, `ds4_025-Microviridae`).

---

## Rescate de genomas (señales ortogonales) — demostración

El subsistema de rescate (ahora por defecto en `run`) distingue limpiamente el
genoma completo del fragmentado:

| Muestra | graph-circular | DTR / ITR | clase `complete` | grupos reconciliación |
|---|---|---|---|---|
| uce01 (completo) | **1** | 2 DTR | 2 | 2 |
| uce04 (fragmentado) | 0 | — | — | 13 |
| uisek01 | 0 | 1 ITR | — | 38 |

- En **uce01** la circularidad del grafo de ensamblaje (graph-circular=1) + DTR
  confirman el genoma completo cerrado.
- En **uce04** graph-circular=0 y 13 grupos de reconciliación reflejan el estado
  fragmentado — exactamente la señal que el rescate está diseñado para capturar.

---

## Bitácora de incidencias

- **Rescate integrado por defecto (PR #52).** Las señales de rescate
  (DTR/ITR, GC-skew, circularidad de grafo, CV de cobertura, terminus de
  empaquetamiento, enlace PE → confianza noisy-OR calibrada + reconciliación)
  ahora corren automáticamente en cada `phageflow run` (paso `rescue` tras
  coverage), escribiendo `reports/rescue_signals/<muestra>/`. Escape: `--no-rescue`.
- **Pharokka `--dnaapler` en fragmentos (PR #53) — resuelto.** El doble `WARN`
  (uno genérico `Non-zero exit (1)`, otro con volcado del comando) en contigs
  fragmentados sin terminasa era una condición **esperada y ya manejada** (el
  pipeline reintenta sin reorientar). Ahora se sondea con `check=False` y se
  degrada a una sola nota `INFO`; el genoma se anota igual, solo se quita el ruido.
- **Kraken2 `>80 %` unclassified** en preparaciones de fago purificado: esperado
  (reads de fago no están en la DB bacteriana → se retienen), no es fallo.
- **PhageRBPdetect activado (PR #74).** `download-databases --phagerbpdetect`
  instala los perfiles HMM (reutiliza hmmsearch, sin env nuevo). Validado en
  uisek03: +RBP en 3/6 candidatos (001 4→6, 002 0→1, 003 1→2).
- **Dereplicación de genomas pequeños por ANI (uisek04) — resuelto (PR #77).**
  El Módulo 06 no fusionaba el par de Inovirus idénticos uisek04_002/003 (6.5 kb,
  ANI 100% según el Módulo 13). Causa: con pyskani presente, `_dereplicate`
  enrutaba **todos** los genomas por skani y omitía el camino de genomas pequeños
  (minimap2/blastn); skani submuestrea marcadores a <~10–20 kb, así que su
  fracción alineada para el Inovirus caía bajo el umbral (85%) y el par no
  agrupaba. El Módulo 13 (blastn) sí los reconocía, así que el resultado final era
  correcto, pero el colapso debía ocurrir en el Módulo 06. **Corrección aplicada**:
  tras skani, una pasada minimap2 sobre los genomas `< _SMALL_GENOME_THRESH`
  (20 kb) y unión monótona de clusters con el helper `_merge_clusterings` (solo
  junta, nunca separa → no regresa uisek02, cuyo par ya lo colapsa skani).
  Degradación limpia si falta minimap2 (queda el resultado de skani). 400 tests
  (4 nuevos). **Validado en victus** (uisek04 `--from-module quality --force`):
  el Módulo 06 muestra `+ small-genome minimap2 pass` y colapsa **5 → 3**; el
  Módulo 13 reporta **0 redundantes** y el pipeline termina OK. El warning de
  Caudoviricetes sobre 2 candidatos grandes no solapantes (001 + 003) es un caso
  distinto —fragmentos no solapantes del mismo contig-set, grupos species-level
  separados (similitud 0.2%)— que el pipeline correctamente no fuerza a colapsar.
