# PhageFlow — Fase 2: resultados en muestras reales

Registro de hallazgos al aplicar el pipeline completo sobre reads Illumina
reales, muestra por muestra. Documento vivo: se actualiza conforme avanza cada
muestra.

- **Pipeline**: PhageFlow v1.0.0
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
| Kraken2 | ⬜ no instalada | requerida solo para modo host-removal Kraken2/virome y para el diagnóstico de contaminación Nivel A (advisory) |
| RBP HMMs | ⬜ no configurada | opcional (Módulo 12); se salta sin error |

**Notas de entorno**
- Kraken2 no es bloqueante para muestras en modo bwa-mem2 / host-FASTA local:
  solo se omite el chequeo Nivel A (diagnóstico, no elimina reads). Se descargará
  (`phageflow download-databases --kraken2`) si aparece una muestra virome.
- La clave `phold:` del config es obsoleta (Phold fue removido del pipeline); se
  ignora, no requiere acción.

---

## Muestras

_(pendiente: inventario de muestras — se completa al arrancar la muestra 1)_

<!--
Plantilla por muestra (se rellena una por una):

### Muestra NN — <sample_id>

- **Input**: R1/R2 (nº de reads, longitud)
- **Modo host-removal**: bwa-mem2 (accession) | host-FASTA | Kraken2
- **Comando**:

| Módulo | Resultado clave |
|---|---|
| 01 QC | |
| 02 Host removal | |
| 03 Assembly | nº contigs, N50, longitud máx |
| 04 Coverage | |
| 05 Viral ID | nº contigs virales (high/medium) |
| 06 Quality | nº candidatos por tier (complete/HQ/MQ/...) |
| 07 Annotation | |
| 08 Resistance | biosafety_flag |
| 09 Lifestyle | lytic/temperate/chronic |
| 10 Taxonomy | género/especie ICTV |
| 11 Counter-defense | arsenal anti-defensa |
| 12 RBP/depol | has_depolymerase |
| 13 Compare | redundancia / fragmentos |
| 14 Therapeutic | PASS / REVIEW / FAIL + razones |

- **Rescate (rescue-signals)**: señales por contig, confidence / calibrated_confidence
- **Hallazgos / incidencias**:
-->

---

## Bitácora de incidencias

_(se registran aquí problemas, warnings relevantes y sus resoluciones)_
