# Punti aperti dei design JSON e RNAML

Elenco dei punti di progetto non ancora decisi, o decisi solo per default. Le questioni chiuse sono documentate nelle specifiche: [design JSON](json-export/json-schema-spec.md) (§1, §8) e [design RNAML](rnaml-export/rnaml-mapping-spec.md) (§2, §9). Gli identificatori Q/R sono quelli storici e non vengono rinumerati.

| | |
|---|---|
| **Data** | 2026-12-23 |
| **Documenti** | [design JSON](json-export/json-schema-spec.md) · [design RNAML](rnaml-export/rnaml-mapping-spec.md) |

## Quadro sintetico

| ID | Tema | Decisione | Default applicato | Riguarda |
|---|---|---|---|---|
| **Q1** | `authSeqId` senza riferimento per RNApolis | accettare il fallback o produrre `null` | fallback posizione+1 | JSON |
| **Q4** | `header` duplica campi promossi; `pdbId` eterogeneo | tenere così? | tenuto | JSON |
| **R8** | strutture multi-catena | trattamento rinviato | una sola `molecule` per documento | JSON e RNAML |
| **R9** | `pdbId` di FR3D (`1YMO_A`) non è un PDB ID | tenere verbatim? | verbatim | JSON e RNAML |
| **R10** | `?` per le posizioni non modellate nella `numbering-table` | adottare la variante? | non adottata (soli interi 1…N) | RNAML |

---

### Q1 — `authSeqId` senza riferimento per RNApolis

**Contesto.** Il formato `.3db` (dot-bracket e sequenza) non contiene numerazione. Senza riferimento `RnaModelEnricher` deriva `authSeqId = position + 1`, valore che il JSON non può distinguere da un numero reale e che è sbagliato ogni volta che la numerazione reale non parte da 1 o non è densa. Con un riferimento mmCIF/PDB RNApolis riceve invece i numeri d'autore del riferimento. FR3D e Barnaba riportano il numero reale e non sono interessati. L'RNAML non scrive `authSeqId`.

**Opzioni.** (A) mantenere il fallback documentato; (B) `authSeqId = null` senza riferimento (il tipo ammette già `null`); (C) un flag di origine, che richiede una modifica a modello e schema.

**Regola.** L'exporter non corregge il valore da solo: due fonti di verità.

**Se non si decide:** (A).

### Q4 — `header` duplica campi promossi; formato di `pdbId` non omogeneo

`header` è la copia verbatim di `headerInfo` e ripete `PDB ID`/`Tool Version`, già promossi a `structure.pdbId`/`provenance.toolVersion`. Tenerlo così è lossless (due righe di overhead). `pdbId` non è omogeneo fra tool (`"1YMO_A"` FR3D, `"1YMO"` x3dna): coerente con la regola «nessuna normalizzazione», ma chi unisce documenti di tool diversi deve tenerne conto (vedi R9). **Se non si decide:** tenere.

### R8 — strutture multi-catena

La versione 1.0.0 gestisce strutture a singola catena (PDB o mmCIF). Nessuno dei 54 campioni è multi-catena e il comportamento su più catene non è coperto da dati reali. Sono da definire per una versione futura: la collocazione in `rnaml/interactions`, il `molecule-id ref`, la numerazione delle posizioni per molecola (RNAML riparte da 1 per molecola), la collocazione di triple che attraversano catene e l'assunzione del JSON che `structure.modelId`/`authAsymId` siano uniformi (json spec §6.3, regola 5). La regola del §4 della spec RNAML vale per una catena. **Default:** una sola `molecule` per documento.

### R9 — `pdbId` di FR3D non è un PDB ID

FR3D riporta `"1YMO_A"` nel campo `pdb_id`: è l'identificativo del file (con suffisso di catena), non un PDB ID. Metterlo in `database-entry` come `database=PDB` (RNAML) o in `structure.pdbId` (JSON) è semanticamente improprio. Coerente con «nessuna normalizzazione», è lasciato verbatim. Alternativa: normalizzare nel listener (`1YMO`), ma sarebbe un valore derivato. **Se non si decide:** verbatim.

### R10 — variante «`?` per le posizioni non modellate» nella `numbering-table`

Il DTD dichiara la `numbering-table` come «space delimited integers»: la costruzione adottata (alternativa 3) scrive i soli interi 1…N, senza `?`, rispettando il tipo per intero. La variante con `?` sulle posizioni non modellate è da confermare. Se verrà adottata, si applica in un solo punto, `RnamlExporter.numberingTableTokens`. **Se non si decide:** soli interi 1…N.
