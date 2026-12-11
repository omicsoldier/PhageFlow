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
| RBP HMMs | ⬜ no configurada | opcional (Módulo 12); se salta sin error |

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

> Las corridas previas de UCE se borraron para re-ejecutar con el pipeline
> actual. Las tablas por módulo de abajo recogen los hallazgos **estables**
> (biología, no afectada por la limpieza de logs); las métricas numéricas
> exactas se refrescan con la re-corrida y se marcan _(pendiente re-corrida)_
> donde aún no se han vuelto a capturar.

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

- **Modo host-removal**: bwa-mem2 (accesiones ST258)
- **Resultado terapéutico**: **PASS**. Métricas por módulo _(pendiente re-corrida)_.

### UCE 03 — host ST258

- **Modo host-removal**: bwa-mem2 (accesiones ST258)
- **Resultado terapéutico**: **PASS**. Métricas por módulo _(pendiente re-corrida)_.

### UCE 04 — host ST258

- **Modo host-removal**: bwa-mem2 (accesiones ST258)
- **Resultado terapéutico**: **REVIEW** — ensamblaje **fragmentado**, 5 candidatos.
- Reconciliación de fragmentos: 2 grupos (G1/G2). No es un fago distinto: ver
  síntesis UCE (misma especie que uce01–03, recuperada fragmentada).

### UCE 04 (Kraken2) — `uce04k2`

- **Modo host-removal**: Kraken2 (sin accesiones).
- **Resultado**: fragmentado igual que uce04; los contigs resultantes son
  **byte-idénticos** a los de uce04 → la fragmentación es intrínseca a los
  reads/ensamblaje, no al modo de host-removal.

### UISEK 01 — MRSA

- **Modo host-removal**: bwa-mem2 (accesiones MRSA).
- **Resultado terapéutico**: 3 fagos candidatos:
  - *Rosenblumvirus* — **completo** → **REVIEW**
  - *Silviavirus* — 66 % completitud → **REVIEW**
  - candidato **temperado** → **FAIL** (estilo de vida no lítico)
- **Rescate**: ITR en 1 contig, graph-circular 0, 38 grupos de reconciliación.

### UISEK 02 — *E. faecalis*

- **Modo host-removal**: bwa-mem2 (accesiones *E. faecalis*: GCF_000007785.1, GCF_000172575.2).
- **Anotación (Módulo 07)**: 2 candidatos, ambos de 1 contig:
  - `uisek02_001`: 6,538 bp, 13 CDS, **9/13 anotados (69.2 %)**, 4 hipotéticos, tRNA 0.
  - `uisek02_002`: 12 CDS, **8/12 anotados (66.7 %)**, 4 hipotéticos, tRNA 0.
  - Pharokka reorientó sin `--dnaapler` (fragmentos sin terminasa; ahora nota
    `INFO`, no `WARN` — PR #53).
- Resto de módulos / terapéutico _(pendiente re-corrida con pipeline nuevo)_.

### UISEK 03 — MRSA

_(pendiente)_

### UISEK 04 — *E. faecalis*

_(pendiente)_

---

## Síntesis UCE

- **Las cuatro muestras UCE son el mismo fago**: fastANI inter-muestra ≈ **100 %**
  de identidad entre todos los contigs UCE.
- El genoma de referencia es **completo y circular**, género ***Taipeivirus***
  (recuperado íntegro en uce01, uce02, uce03 y en modo Kraken2 uce01k2).
- uce04 / uce04k2 recuperan **el mismo fago pero fragmentado** (no es diversidad
  biológica): los contigs de uce04 y uce04k2 son byte-idénticos, confirmando que
  la fragmentación proviene del ensamblaje de esa muestra, independiente del modo
  de host-removal.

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
