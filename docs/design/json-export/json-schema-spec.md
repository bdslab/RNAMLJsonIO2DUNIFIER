# Schema JSON per RNA2DUnifier — specifica di design

| | |
|---|---|
| **Stato** | **Implementato** — `JsonExporter`, schema versione 0.5.0 |
| **Versione schema** | `0.5.0` |
| **Data** | 2026-12-30 |
| **File collegati** | [`rna2dunifier-structure.schema.json`](rna2dunifier-structure.schema.json) (JSON Schema 2020-12), [`JsonExporter.java`](../../../src/main/java/it/unicam/cs/bdslab/rna2dunifier/exporter/JsonExporter.java), [esempio mc-annotate](examples/1YMO_A.mcannotate.example.json), [esempio x3dna-DSSR](examples/1YMO_A.x3dna.example.json), [esempio con riferimento mmCIF](examples/4PLX_B.bpnet.reference.example.json), test: [`JsonExporterTest`](../../../src/test/java/it/unicam/cs/bdslab/rna2dunifier/exporter/JsonExporterTest.java), [`JsonExporterSchemaValidationTest`](../../../src/test/java/it/unicam/cs/bdslab/rna2dunifier/exporter/JsonExporterSchemaValidationTest.java), [`JsonExporterReferenceTest`](../../../src/test/java/it/unicam/cs/bdslab/rna2dunifier/exporter/JsonExporterReferenceTest.java) |

Questo documento è il riferimento principale; lo JSON Schema ne è la trascrizione formale, `JsonExporter` ne è l'implementazione e gli esempi ne sono l'illustrazione. Se divergono, prevale questo documento.

Questa versione (0.5.0) descrive l'exporter realmente implementato, non una proposta.

La versione 0.4.0 aggiunge i residui non modellati: con un riferimento mmCIF/PDB la tabella `residues[]` ha una riga per ogni posizione 1…N del riferimento, un residuo senza coordinate si riconosce da `authSeqId = null`, e compaiono `residues[].labelSeqId` e `structure.labelAsymId` (§1.1). La versione 0.5.0 riporta l'orientamento cis/trans anche per le coppie di famiglia `unknown`, quando il tool lo fornisce (§1.2).

---

## 1. Sintesi delle decisioni

| # | Decisione | Motivo in una riga |
|---|---|---|
| D1 | Un valore non riportato dal tool è **`null` esplicito**; le chiavi non sono mai omesse | forma fissa, validazione stretta, distingue "il tool non lo dice" da "l'exporter ha dimenticato il campo" (§3) |
| D2 | Tabella `residues` separata; le interazioni referenziano i residui per `position` | ogni residuo ha più campi e compare in molte interazioni: senza tabella si ripeterebbero per coppia |
| D3 | `pdbId` promosso a `structure.pdbId` | nel modello nasce come voce di `headerInfo` (livello struttura); è uniforme in tutti i campioni |
| D4 | `modelId`, `authAsymId`, `provenance` promossi a `structure` (non più ripetuti su ogni residuo/interazione) | Un documento è l'analisi di *un* tool su *una* struttura, quindi questi tre valori sono identici su ogni residuo/interazione che il documento contiene; ripeterli è puro overhead. Sostituisce D4 della versione 0.1.0 del documento (provenienza inline), che risolveva la questione nella direzione opposta |
| D5 | `annotationType` **eliminato** da `provenance` | era l'unico modo di distinguere coppia/stacking/tripla quando la provenienza era ripetuta ovunque; con la provenienza a livello di documento (D4) l'informazione è già implicita nell'array che contiene l'interazione, quindi il campo è puramente ridondante |
| D6 | `baseTriples[]` non porta più `confirmedByTool`/`derivedFromPairs` | In JSON le triple si includono senza flag, perché sono *sempre* derivate per costruzione (nessun tool supportato le riporta); il flag non distinguerebbe mai nulla finché resta così |
| D7 | `interChain` **rimosso** da `basePairs[]`/`stackings[]` | Il concetto intra/inter-catena è eliminato dal modello dati, in nessun formato di export |
| D8 | L'exporter è una **proiezione pura**: nessun valore viene calcolato, mappato o normalizzato in fase di export | le regole di fedeltà stanno nei listener/enricher, non in un terzo posto (§3.4) |
| D9 | Unica eccezione D8: `sequence` vuota (`""`) nel modello → `null` in JSON | `""` nel modello significa "non disponibile"; non va mai ricostruita (a differenza del BPSEQ, che riempie con `N`) |
| D10 | Risoluzione di `position` per riferimento (`IdentityHashMap`), non per uguaglianza di valore | `ResidueId` non definisce `equals()`/`hashCode()`; `RnaModelEnricher` ora riusa la stessa istanza per ogni posizione invece di ricalcolarla ad ogni occorrenza (vedi §6.1) — scelto al posto di aggiungere `equals()`/`hashCode()` al modello |
| D11 | `originalLabel` **rimosso del tutto** dal modello Java e da entrambi i formati di export | Valorizzato solo da x3dna-DSSR (`"WC"`, `"Wobble"`, `"Hoogsteen"`…, spesso comunque `null`), sempre `null` per gli altri 6 tool su 7: non giustifica la complessità di mantenerlo. Non era mai stato scritto in RNAML (nessuno slot nativo, §6 del design RNAML); qui sparisce anche dal JSON e dal modello a monte |

Le decisioni D4-D7 chiudono le questioni sulla provenienza e sull'assetto di `baseTriples[]`/`interChain`; D11 quella su `originalLabel`; anche quella sull'`insertionCode` di bpnet è chiusa (vedi §8). Restano aperti **Q1** (`authSeqId` non reale per RNApolis senza riferimento), **Q4** (duplicazione `header`/formato `pdbId`) e il multi-catena (**R8**), descritti in [`../open-questions.md`](../open-questions.md).

### 1.1 Differenze 0.3.0 → 0.4.0

| Punto 0.3.0 | Ora (0.4.0) |
|---|---|
| `residues[]` ha solo le posizioni referenziate da un'interazione | **Senza riferimento: invariato.** **Con un riferimento (D-JSON-1): una riga per ogni posizione 1…N del riferimento**, senza buchi, compresi i residui senza interazioni e quelli senza coordinate. `position` = posizione di riferimento |
| `authSeqId` è un intero, mai `null` | **`authSeqId` può essere `null`**: con un riferimento significa «residuo non modellato» (D-JSON-2). Il riconoscimento è solo questo: **non esiste un campo `modelled`**. Il fallback posizione+1 vale solo per i residui delle coppie senza riferimento |
| — | **`residues[].labelSeqId`** (intero ≥ 1 o `null`, sempre presente): la posizione del residuo nella sequenza completa del riferimento (`_entity_poly_seq.num`). `null` senza riferimento, con un riferimento PDB e con un mmCIF senza sequenza completa |
| — | **`structure.labelAsymId`** (stringa o `null`, sempre presente), accanto a `authAsymId` (D-JSON-3, stessa logica di D4: uniforme nel documento). È il `label_asym_id` dell'mmCIF |
| `structure.modelId`/`authAsymId` `null` se il documento non ha interazioni | Con un riferimento e zero interazioni, il «residuo rappresentativo» è il primo della tabella del riferimento: `modelId`, `authAsymId` e `labelAsymId` sono valorizzati. Senza riferimento restano `null` |
| `insertionCode`: «solo bpnet, sempre `?`» | Superato: bpnet non salva `?` (il valore è `null`); il codice lo riportano x3dna-DSSR, mc-annotate, FR3D (formato testuale) e Barnaba (con `# residue-map`). Con un riferimento i residui senza interazioni prendono il codice del riferimento |
| `schemaVersion` `"0.3.0"` | `"0.4.0"` |

Nessuna chiave è stata rimossa o rinominata: sono cambi additivi, più il tipo di `authSeqId` allargato a `null`. I documenti senza riferimento differiscono dai 0.3.0 solo per `schemaVersion` e per le due chiavi nuove, entrambe `null` (verificato rigenerando i due esempi esistenti).

### 1.2 Differenze 0.4.0 → 0.5.0

| Punto 0.4.0 | Ora (0.5.0) |
|---|---|
| `cisTransOrientation` sempre `null` se `normalizedFamily` è `unknown` | **Se la famiglia è `unknown` vale `cis`, `trans` o `null`**: è l'orientamento letto dal tool (x3dna-DSSR, mc-annotate, RNAview), `null` se il tool non lo riporta. Per le famiglie note il vincolo non cambia: `cis` con le `c*`, `trans` con le `t*` |
| `firstEdge`/`secondEdge` `null` per RNAview quando uno dei due edge è `.` o `?`, e per mc-annotate quando la riga non ha `cis`/`trans` | L'edge noto è conservato: `H/. tran` di RNAview dà `H` e `null`; `O2'/Hh` di mc-annotate senza orientamento dà `null` e `H`. La famiglia resta `unknown` |
| `schemaVersion` `"0.4.0"` | `"0.5.0"` |

Nessuna chiave è stata aggiunta, rimossa o rinominata. I documenti differiscono dai 0.4.0 solo per `schemaVersion` e, nelle coppie `unknown`, per `cisTransOrientation`, `firstEdge` e `secondEdge`.

---

## 2. Inventario completo dei campi del modello

Ricavato leggendo il codice di `dev` e confermato eseguendo i 7 parser reali su tutti i 54 file di `src/test/resources/rna-output/` (vedi §7). "Nullabilità effettiva" = cosa può davvero uscire da `RnaModelEnricher`; dove differisce dal tipo Java è indicato.

**Legenda tool** — **F** FR3D · **V** RNAview · **P** RNApolis · **M** mc-annotate · **B** Barnaba · **N** bpnet · **X** x3dna-DSSR.
**Simboli** — ✓ riportato dal tool · ◇ valorizzato dal modello/enricher, *non* riportato dal tool · △ solo in alcune varianti/righe · — mai valorizzato.

### 2.1 `ExtendedRNASecondaryStructure` (struttura originale, invariata)

| Campo | Tipo Java | Nullabilità | Note |
|---|---|---|---|
| `sequence` | `String` | mai `null`, ma `""` = assente | vuota per **F, V, X** (i loro listener non la ricostruiscono); presente per P, M, B, N |
| `pairs` | `List<Pair>` | mai `null` | carrier interno pre-arricchimento (vedi 2.2); non esportato come tale |
| `canonical` | `List<Pair>` | mai `null` | sottoinsieme derivabile (`normalizedFamily == "cWW"`); non esportato |
| `headerInfo` | `Map<String,String>` | mai `null`, spesso vuota | chiavi osservate: `PDB ID`, `Chain ID` (F); `strand_name` (P); `File name` (B); `PDB ID` o `Tool Version` (X) |

### 2.2 `Pair` (carrier interno) e `BondType`

| Campo | Tipo Java | Nullabilità | Destinazione nel JSON |
|---|---|---|---|
| `pos1`, `pos2` | `int` | — | `firstResidue` / `secondResidue` (= `pos + 1`) |
| `type` | `BondType` | effettivamente non null | `normalizedFamily` (o `stackings[]` se `STACKING`) |
| `nucleotide1`, `nucleotide2` | `String` | null | **non esportati**: assorbiti da `residues[].residueName` (grezzo) e `structure.sequence` (normalizzata) |
| `residue1`, `residue2` | `ResidueId` | null | tabella `residues` |
| `firstEdge`, `secondEdge` | `String` | null | `basePairs[].firstEdge/secondEdge` |
| `strandOrientation` | `String` | null | `basePairs[].strandOrientation` |
| `saengerClassification` | `String` | null | `basePairs[].saengerClassification` |
| `stackingTopology` | `String` | null | `stackings[].topology` |

`BondType` — 14 valori: `UNKNOWN` (`"unknown"`), `STACKING` (`"stacking"`) e le 12 famiglie Leontis-Westhof `cWW tWW cWH tWH cWS tWS cHH tHH cHS tHS cSS tSS`. In JSON si usa `getInfo()`; `STACKING` non compare mai in `basePairs` (quelle interazioni vanno in `stackings`).

`originalLabel` (valorizzato solo da x3dna-DSSR, dal campo grezzo `"name"`) è stato **rimosso del tutto** (D11): non esiste più né su `Pair` né altrove nel modello.

### 2.3 `ResidueId` (tutti i campi nullable nel tipo)

| Campo | Tipo Java | Effettiva dopo l'enricher |
|---|---|---|
| `pdbId` | `String` | null tranne F e X(full) |
| `modelId` | `Integer` | **`1` senza riferimento** (default autorizzato); **con un riferimento, il `modelNumber` del riferimento** per ogni residuo |
| `authAsymId` | `String` | null per P e B |
| `authSeqId` | `Integer` | **non null senza riferimento** (il numero del tool; fallback = posizione+1 solo per RNApolis, vedi Q1); **`null` per un residuo del riferimento senza coordinate** |
| `insertionCode` | `String` | `null` se il residuo non ha codice o se il tool non lo riporta (bpnet non salva `"?"`); il codice scritto dal tool per x3dna-DSSR, mc-annotate, FR3D (formato testuale) e Barnaba (con mappa); con un riferimento, il codice del riferimento per i residui senza interazioni e per quelli di RNAView, bpnet e RNApolis |
| `residueName` | `String` | non null nei campioni (fallback = nucleotide normalizzato) |
| `labelAsymId` | `String` | null senza riferimento o con un riferimento PDB; `label_asym_id` con un mmCIF |
| `labelSeqId` | `Integer` | null senza riferimento, con un PDB e con un mmCIF senza sequenza completa; la posizione di riferimento (1…N) con un mmCIF con sequenza completa |

`ResidueId` non definisce `equals()`/`hashCode()` (identità per riferimento, di default): vedi §6.1 per come l'exporter risolve comunque `position` in modo affidabile senza introdurli.

### 2.4 Interazioni e contenitore

| Classe | Campo | Tipo Java | Nullabilità |
|---|---|---|---|
| `AnalysisProvenance` | `toolName` | `String` | non null (nome di `ToolType`) |
| | `toolVersion` | `String` | null tranne X (variante *pair-only*) |
| | `executionDate` | `String` (ISO-8601) | non null, generata a runtime |
| | `annotationType` | `String` | nullable; usato solo per le tre `AnalysisProvenance` per-interazione interne all'enricher, **non esportato** (D5) |
| `Interaction` (astratta) | `provenance` | `AnalysisProvenance` | non null |
| `BasePairInteraction` | `firstResidue`, `secondResidue` | `ResidueId` | non null |
| | `cisTransOrientation` | `String` | derivato da `normalizedFamily`; se `unknown`, quello letto dal tool, o null |
| | `normalizedFamily` | `BondType` | effettivamente non null |
| | `firstEdge`, `secondEdge`, `strandOrientation`, `saengerClassification` | `String` | null |
| `StackingInteraction` | `firstResidue`, `secondResidue` | `ResidueId` | non null |
| | `topology` | `String` | null |
| `BaseTripleInteraction` | `residues` | `List<ResidueId>` | esattamente 3 |
| | `confirmedByTool` | `boolean` | non null (sempre `false` oggi); **non esportato** (D6) |
| | `derivedFromPairs` | `boolean` | non null (sempre `true` oggi); **non esportato** (D6) |
| `EnrichedRNASecondaryStructure` | `source`, `basePairInteractions`, `stackingInteractions`, `baseTripleInteractions` | — | liste mai null |
| | `residueByPosition` | `SortedMap<Integer,ResidueId>` | mai `null` (può essere vuota) |
| | `referenceResidues` | `SortedMap<Integer,ResidueId>` | mai `null`; **vuota senza riferimento**, altrimenti una voce per ogni posizione del riferimento (chiave = posizione − 1) |
| | `provenance` | `AnalysisProvenance` | **mai null**, anche a zero interazioni (vedi §6.1) |

`isInterChain()` su `BasePairInteraction`/`StackingInteraction` e `BasePairInteraction.computeInterChain()` sono stati rimossi (D7): non compaiono più nel modello, non solo nell'export.

`residueByPosition` e `provenance` (a livello di `EnrichedRNASecondaryStructure`, non di singola interazione) sono due aggiunte additive, descritte in dettaglio al §6.1: la prima è ciò che rende possibile costruire `residues[]` e risolvere `position` nelle interazioni; la seconda è ciò che popola `structure.provenance`.

---

## 3. Decisione D1: `null` esplicito oppure chiave omessa

### 3.1 La scelta

**Ogni chiave definita dallo schema è sempre presente. Un valore che il tool non riporta è `null`.** Le chiavi non vengono mai omesse. Array e oggetti non sono mai `null` (un elenco vuoto è `[]`, un header vuoto è `{}`).

### 3.2 Perché non l'omissione

1. **Coerenza con la policy "nessun dato inventato".** Il progetto distingue "il tool non lo riporta" (→ `null`) da qualunque valore dedotto. Con l'omissione un consumatore non può distinguere *"il tool non lo riporta"* da *"questa versione dello schema non conosce il campo"* o da *"l'exporter ha un bug e non l'ha scritto"*. Con `null` esplicito la prima situazione è l'unica possibile.
2. **Validazione che cattura i bug dell'exporter.** Con tutte le chiavi in `required`, un campo dimenticato è un errore di schema. Con l'omissione un campo dimenticato è indistinguibile da un `null` legittimo e passa silenziosamente. Verificato in `JsonExporterTest` (ogni chiave opzionale asserita presente con valore `null` esplicito quando non valorizzata).
3. **Forma fissa.** Ogni oggetto ha sempre le stesse chiavi: la deserializzazione in tipi (record Java, classi Jackson/Gson, `dataclass`) non richiede logica per i campi mancanti.
4. **I valori assenti non sono l'eccezione.** Sui 54 campioni reali (§7) diversi campi opzionali di una coppia sono `null` in una quota sostanziale dei casi, a seconda del tool. Con l'omissione i documenti di tool diversi avrebbero forme molto diverse.

### 3.3 Contro-argomenti considerati

| Contro | Risposta |
|---|---|
| Documenti più lunghi | Costo reale ma modesto in assoluto (atteso minore ora che `modelId`/`authAsymId`/`provenance` non sono più ripetuti su ogni residuo/interazione, D4); lo si paga per i vantaggi 1-3. |
| RNAML/XML omette gli elementi opzionali | Vero, ma è un altro formato con altra semantica di "assente"; l'exporter RNAML ha la sua convenzione (vedi [`rnaml-mapping-spec.md`](../rnaml-export/rnaml-mapping-spec.md) §3). Non è un motivo per imporla a JSON. |
| `null` e `false`/`0` si confondono | Non in questo schema: i due booleani di `baseTriples` non sono più esportati (D6); non resta alcun campo booleano tri-stato (`interChain` è stato rimosso, D7). |

### 3.4 Regole che ne discendono

1. **`null`, mai un sostituto.** Mai `""`, `"n/a"`, `"--"`, `"?"`, `0`, `false` al posto di un dato assente. (I marcatori "non applicabile" propri dei tool — `n/a` di RNAview, `--` di x3dna per Saenger — sono già `null` nel modello; l'exporter non li vede.)
2. **`""` → `null` solo per `structure.sequence`** (D9): è l'unico punto in cui il modello usa una stringa vuota come "assente". L'exporter **non** ricostruisce la sequenza dai residui né la riempie con `N` (lo fa il `BpseqExporter`, ma è un comportamento specifico del BPSEQ). Verificato in `JsonExporterTest#emptySequenceBecomesNull`.
3. **Nessuna trasformazione di valori** (D8): stringhe verbatim (`"1YMO_A"` di FR3D e `"1YMO"` di x3dna restano diversi), nessun cambio di maiuscole, nessuna armonizzazione fra tool.
4. **Difetti noti nel modello non si "sistemano" nell'exporter**: vanno corretti nel listener/enricher, non qui (Q1 in [`open-questions.md`](../open-questions.md), ancora aperto). Un exporter che li correggesse in silenzio creerebbe due fonti di verità.

### 3.5 Le due eccezioni già presenti nel modello

`modelId` (`1` senza riferimento; con un riferimento il modello letto, `modelNumber`) e `authSeqId` (fallback posizione+1 quando il tool non lo riporta: oggi solo RNApolis, senza riferimento) sono valori che il modello *produce* invece di lasciare `null`. Il JSON non può distinguerli da un valore riportato dal tool. Per `modelId` è una decisione esplicita; per `authSeqId` è la questione **Q1**, ancora aperta. Con un riferimento il fallback non si applica ai residui del riferimento: `authSeqId` è `null` se il residuo non ha coordinate (§6.4).

---

## 4. Struttura del documento

```
{
  "schemaVersion": "0.5.0",
  "structure":   { pdbId, sequence, header{}, modelId, authAsymId, labelAsymId, provenance{} },
  "residues":    [ { position, authSeqId, insertionCode, residueName, labelSeqId } ],
  "basePairs":   [ { firstResidue, secondResidue, normalizedFamily, cisTransOrientation,
                     firstEdge, secondEdge, strandOrientation, saengerClassification } ],
  "stackings":   [ { firstResidue, secondResidue, topology } ],
  "baseTriples": [ { residues[3] } ]
}
```

Un documento rappresenta **un'analisi di un tool su una struttura**, cioè un `EnrichedRNASecondaryStructure`. `modelId`, `authAsymId`, `labelAsymId` e `provenance` vivono **solo** in `structure` (D4, D-JSON-3): non sono mai ripetuti altrove nel documento.

**`position` non è `authSeqId`.** Senza riferimento, `position` è l'ordinale 1-based interno (`Pair.pos + 1`, lo stesso indice del BPSEQ) ed è la chiave con cui le interazioni puntano alla tabella dei residui; `authSeqId` è il numero di residuo riportato dal tool. Coincidono quando la numerazione è densa a partire da 1 e **divergono** altrimenti: nell'[esempio x3dna](examples/1YMO_A.x3dna.example.json) `position 11` è il residuo `authSeqId 15`, perché x3dna numera solo i residui che compaiono in `pairs`. Con un riferimento, `position` è la posizione nella sequenza completa del riferimento (1…N, senza buchi in `residues[]`); con un mmCIF con sequenza completa coincide con `labelSeqId`. Nell'[esempio con riferimento](examples/4PLX_B.bpnet.reference.example.json) i residui 56, 57 e 58 hanno `authSeqId` `null`: nel file di 4PLX non hanno coordinate.

**Senza riferimento**, `residues` contiene **solo i residui referenziati da almeno un'interazione**: i residui che non partecipano ad alcuna interazione non hanno un `ResidueId` nel modello e quindi non compaiono (dove il tool fornisce la sequenza, `structure.sequence` li copre tutti). **Con un riferimento** contiene **una riga per ogni posizione del riferimento** (§6.4).

---

## 5. Specifica campo per campo

Le colonne dei tool usano la legenda del §2. Una riga "tutti" significa che il campo è sempre valorizzato con lo stesso significato.

### 5.1 Radice

| Campo | Tipo | Null? | Descrizione |
|---|---|---|---|
| `schemaVersion` | string (const `"0.5.0"`) | no | versione dello schema |
| `structure` | object | no | vedi 5.2 |
| `residues` | array | no (può essere `[]`) | tabella residui, ordinata per `position` crescente, `position` unici. Senza riferimento: i soli residui con interazioni; con un riferimento: tutte le posizioni 1…N (§6.4) |
| `basePairs` | array | no | interazioni non-stacking, nell'ordine prodotto dal parser |
| `stackings` | array | no | interazioni di stacking; `[]` per F, P, N, X |
| `baseTriples` | array | no | triple derivate |

### 5.2 `structure`

| Campo | Tipo | Null? | F | V | P | M | B | N | X | Descrizione |
|---|---|---|---|---|---|---|---|---|---|---|
| `pdbId` | string | sì | ✓ | — | — | — | — | — | △ | valore verbatim di `headerInfo["PDB ID"]`. F: `"1YMO_A"` (id con suffisso catena); X: `"1YMO"`, solo nella variante JSON *full* (`metadata.str_id`) |
| `sequence` | string | sì | — | — | ✓ | ✓ | ✓ | ✓ | — | `sequence[position-1]` è il nucleotide in `position`; `null` se il tool non la fornisce |
| `header` | object<string,string> | no | ✓ | — | ✓ | — | ✓ | — | ✓ | copia verbatim di `headerInfo`. Duplica di proposito `PDB ID` (già in `pdbId`) e `Tool Version` (già in `provenance.toolVersion`) per essere lossless (Q4) |
| `modelId` | integer | sì | ◇ | ◇ | ◇ | ◇ | ◇ | ◇ | ◇ | **promosso qui da `residues[].modelId` (D4)**. `1` senza riferimento (unico default inventato autorizzato); con un riferimento, il `modelNumber` del riferimento (1 se omesso); `null` solo se il documento non ha alcuna interazione e nessun riferimento |
| `authAsymId` | string | sì | ✓ | ✓ | — | ✓ | — | ✓ | ✓ | **promosso qui da `residues[].authAsymId` (D4)**. `null` per Barnaba/RNApolis senza riferimento (con un riferimento RNApolis riceve la catena d'autore del riferimento) o se il documento non ha alcuna interazione e nessun riferimento |
| `labelAsymId` | string | sì | ◇ | ◇ | ◇ | ◇ | ◇ | ◇ | ◇ | **nuova nella 0.4.0 (D-JSON-3)**. `label_asym_id` dell'mmCIF di riferimento, che può differire da `authAsymId` (in 5LZA il 16S ha `label_asym_id` `A` e `auth_asym_id` `a`). Nessun tool la riporta (◇ = valorizzata solo con un riferimento mmCIF); `null` senza riferimento, con un riferimento PDB, o se il documento non ha né interazioni né riferimento |
| `provenance` | object | no | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | **promosso qui dalle interazioni (D4)**; vedi 5.6. Sempre presente, anche a zero interazioni (§6.1) |

### 5.3 `residues[]`

| Campo | Tipo | Null? | F | V | P | M | B | N | X | Descrizione |
|---|---|---|---|---|---|---|---|---|---|---|
| `position` | integer ≥ 1 | no | ◇ | ◇ | ◇ | ◇ | ◇ | ◇ | ◇ | posizione 1-based nella numerazione del documento; chiave di riferimento delle interazioni. Con un riferimento è la posizione nella sequenza di riferimento e la tabella non ha buchi |
| `authSeqId` | integer | **sì** | ✓ | ✓ | ◇ | ✓ | ✓ | ✓ | ✓ | numero di residuo, quello che riporta il tool (FR3D: `seq_id`; Barnaba e bpnet: il numero PDB, non il seriale; x3dna, mc-annotate e RNAview: il numero nell'identificativo del residuo). **◇ = fallback posizione+1, non il numero reale: vale solo per RNApolis, che non riporta alcuna identità di residuo, e solo senza riferimento (con un riferimento RNApolis riceve i numeri d'autore del riferimento).** **`null` = residuo non modellato nel riferimento** (0.4.0, D-JSON-2): è l'unico segnale, non c'è un campo `modelled`; ha sempre un `labelSeqId`. Il fallback posizione+1 vale solo senza riferimento |
| `insertionCode` | string | sì | △ | — | — | ✓ | △ | — | ✓ | codice di inserzione del residuo; `null` se il residuo non ne ha o se il tool non lo riporta. Lo riportano mc-annotate (dopo il punto: `A190.A`) e x3dna-DSSR (suffisso `^X`: `A.C190^A`); FR3D solo nel formato testuale (non nel JSON) e Barnaba solo con le righe `# residue-map`. Non lo riportano RNAView, RNApolis e bpnet (la colonna di bpnet vale sempre `?`, che significa «nessun codice» e non viene salvata). Con un riferimento, i residui senza interazioni e quelli di RNAView, bpnet e RNApolis prendono il codice del riferimento, se c'è. Solo nel JSON: il RNAML non lo porta |
| `residueName` | string | sì | ✓ | ✓ | ◇ | ✓ | ◇ | ✓ | ✓ | codice grezzo (`"A23"`, `"GTP"`, `"a"` minuscolo di RNAview); per P è il nucleotide normalizzato, per B il nome letto dal tool |
| `labelSeqId` | integer ≥ 1 | sì | ◇ | ◇ | ◇ | ◇ | ◇ | ◇ | ◇ | **nuova nella 0.4.0 (D-JSON-3)**. Posizione del residuo nella sequenza completa del riferimento (`label_seq_id` = `_entity_poly_seq.num`). Solo con un riferimento mmCIF con sequenza completa; `null` senza riferimento, con un PDB e con un mmCIF senza `_entity_poly_seq`. Vale `position` quando c'è |

`modelId`, `authAsymId` e `labelAsymId` **non** compaiono più qui (D4, D-JSON-3): sono in `structure` (5.2).

### 5.4 `basePairs[]`

| Campo | Tipo | Null? | F | V | P | M | B | N | X | Descrizione |
|---|---|---|---|---|---|---|---|---|---|---|
| `firstResidue`, `secondResidue` | integer ≥ 1 | no | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | `position` nella tabella `residues` |
| `normalizedFamily` | enum | no | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | `cWW tWW cWH tWH cWS tWS cHH tHH cHS tHS cSS tSS unknown`. Edge **riordinati** in forma canonica (`S/W` → `cWS`); l'ordine reale sta in `firstEdge/secondEdge`. `unknown` osservato per V, M, B, X |
| `cisTransOrientation` | enum `cis`/`trans` | sì | ◇ | ◇ | ◇ | ◇ | ◇ | ◇ | ◇ | derivato dal prefisso di `normalizedFamily`; se `unknown`, è quello letto dal tool (V, M, X), o `null` se il tool non lo riporta. Ridondante solo per le famiglie note |
| `firstEdge`, `secondEdge` | enum `W`/`H`/`S` | sì | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | edge grezzo per residuo, **non** riordinato. `null` se il token del tool non è W/H/S (es. mc-annotate `Bs/Bh`) |
| `strandOrientation` | enum `parallel`/`antiparallel` | sì | — | — | — | ✓ | — | — | — | solo mc-annotate |
| `saengerClassification` | string | sì | — | ✓ | — | ✓ | — | — | ✓ | verbatim nel formato del tool: V/M `"XIX"` (V anche `"!(b_s)"`, `"!1H(b_b)"`); X `"19-XIX"`. `n/a` (V) e `--` (X) → `null`. Mai derivato da Leontis-Westhof |

`interChain` (D7) e `provenance` (D4) **non** compaiono più qui: il primo è stato rimosso dal modello, il secondo è in `structure` (5.2). `originalLabel` **non esiste più da nessuna parte** (D11): non è stato spostato, è stato eliminato dal modello.

### 5.5 `stackings[]`

Solo **V, M, B** producono stacking (verificato nel codice dei listener e sui campioni: F, P, N, X → `[]`).

| Campo | Tipo | Null? | V | M | B | Descrizione |
|---|---|---|---|---|---|---|
| `firstResidue`, `secondResidue` | integer ≥ 1 | no | ✓ | ✓ | ✓ | `position` nella tabella `residues` |
| `topology` | enum `upward`/`downward`/`outward`/`inward` | sì | — | ✓ | — | topologia del singolo stacking (terminologia RNAPDBee); solo mc-annotate, sempre valorizzata sulle sue righe. **Non** è lo stacking coassiale fra eliche (escluso) |

Il codice di Barnaba per lo stacking (`>>`, `<<`, `<>`, `><`) ha una semantica direzionale ma è un vocabolario diverso da RNAPDBee ed è escluso esplicitamente: `topology` resta `null` per B. `interChain` e `provenance` non compaiono più qui (D7, D4; vedi 5.4).

### 5.6 `provenance` (in `structure`)

| Campo | Tipo | Null? | Tool | Descrizione |
|---|---|---|---|---|
| `toolName` | enum | no | ◇ tutti | `FR3D RNAVIEW RNAPOLIS MCANNOTATE BARNABA BPNET X3DNA` (nome del `ToolType`, sempre noto) |
| `toolVersion` | string | sì | △ X | verbatim, es. `"DSSR v2.8.1-2026mar12 by xiangjun@x3dna.org"`; solo nella variante *pair-only* di x3dna (top-level `program`) |
| `executionDate` | string `date-time` | no | ◇ | istante UTC ISO-8601 generato dalla pipeline; i test usano l'overload con data esplicita |

`annotationType` (D5) non compare più: con la provenienza unica per documento, il tipo di annotazione è già implicito nell'array (`basePairs`/`stackings`/`baseTriples`) che contiene l'interazione.

### 5.7 `baseTriples[]`

| Campo | Tipo | Null? | Tool | Descrizione |
|---|---|---|---|---|
| `residues` | array di 3 integer | no | tutti (◇) | tre `position` distinte, in ordine crescente |

`confirmedByTool`, `derivedFromPairs` e `provenance` **non** compaiono più qui (D6, D4): nessun tool supportato riporta triple esplicitamente, quindi il flag non distinguerebbe mai nulla; la provenienza è in `structure`.

Le triple sono derivate da `RnaModelEnricher.deriveBaseTriples` (residuo con ≥ 2 partner in coppie classificate, non `STACKING`/`unknown`; deduplica sulla terna ordinata). I file Barnaba di solo stacking producono zero triple.

---

## 6. Regole semantiche e dettagli implementativi

### 6.1 Risoluzione di `position`: `residueByPosition` e l'identità di `ResidueId`

`BasePairInteraction`/`StackingInteraction`/`BaseTripleInteraction` conservano solo l'oggetto `ResidueId` di ciascun residuo, non la sua `position`; per scrivere `firstResidue`/`secondResidue`/`residues[]` come interi, l'exporter deve poter risalire dalla `ResidueId` alla posizione.

`RnaModelEnricher.enrich()` costruisce già internamente una mappa posizione → `ResidueId` (`residueByPosition`, 0-based, la stessa indicizzazione di `Pair.pos1/pos2`) per derivare le triple; è esposta come campo di `EnrichedRNASecondaryStructure` (`getResidueByPosition()`), insieme a `getProvenance()` per la provenienza di documento (§5.6).

**Il problema**: `resolveResidueId()` crea una **nuova istanza** di `ResidueId` ad ogni chiamata, e la vecchia implementazione (`residueByPosition.putIfAbsent(...)` dopo aver già chiamato `resolveResidueId` per entrambi i lati di ogni coppia) significava che solo la *prima* coppia a referenziare una data posizione lasciava la propria istanza nella mappa: ogni coppia successiva che referenzia la stessa posizione costruisce comunque una nuova `ResidueId`, con gli stessi valori ma **un riferimento diverso** da quello nella mappa. `ResidueId` non definisce `equals()`/`hashCode()` (identità di default), quindi una `Map<ResidueId,Integer>` costruita per uguaglianza di valore non avrebbe funzionato, e una basata sul riferimento avrebbe fallito silenziosamente per ogni occorrenza successiva alla prima.

**La soluzione scelta**: `RnaModelEnricher.enrich()` ora usa `residueByPosition.computeIfAbsent(pos, p -> resolveResidueId(...))` invece di risolvere sempre e poi tentare l'inserimento. La prima coppia che tocca una posizione calcola e registra la sua `ResidueId`; ogni coppia successiva che referenzia la stessa posizione **riusa quella stessa istanza** (il lambda passato a `computeIfAbsent` non viene nemmeno invocato) invece di calcolarne una equivalente-ma-diversa. Il risultato: per ogni posizione, *tutte* le interazioni che la referenziano condividono esattamente lo stesso oggetto `ResidueId` — anche quello restituito da `getResidueByPosition()`.

Questo rende `residueByPosition` un indice inverso affidabile **per riferimento**: `JsonExporter` costruisce un `IdentityHashMap<ResidueId,Integer>` da `residueByPosition` (chiave = istanza di `ResidueId`, valore = `position` 1-based) e lo usa per risolvere `firstResidue`/`secondResidue`/`residues[]` di ogni interazione. Se una `ResidueId` referenziata da un'interazione non fosse trovata in questo indice (un bug di modellazione, non un problema di dati del tool), l'exporter **fallisce** con `IllegalStateException` invece di scegliere un valore — stessa filosofia della regola semantica "un solo `ResidueId` per posizione" già nella versione 0.1.0 del documento.

**Alternativa scartata**: aggiungere `equals()`/`hashCode()` a `ResidueId` basati sui campi, e usare una `HashMap` ordinaria. Scartata perché: (a) richiede di fidarsi che due `ResidueId` con campi uguali rappresentino davvero lo stesso residuo in *ogni* caso futuro, un'assunzione che la soluzione scelta non deve fare; (b) `equals()`/`hashCode()` sul modello avrebbero un raggio d'azione più ampio di questo solo problema (qualunque futuro codice che mettesse `ResidueId` in un `Set` o lo confrontasse erediterebbe quella semantica, voluta o no); (c) la soluzione scelta risolve il problema alla radice (un'unica istanza per posizione) invece di aggirarlo a valle.

Verificato in `JsonExporterTest#threePairsSharingAResidue`: due coppie di basi e uno stacking che condividono due residui su tre risolvono tutti alla stessa `position`.

### 6.2 Provenienza di documento anche a zero interazioni

`structure.provenance` (§5.6) deve essere sempre presente, ma un `AnalysisProvenance` esisteva solo agganciato a un'interazione (`Interaction.getProvenance()`): se una struttura non avesse alcuna interazione (nessuna coppia, nessuno stacking, nessuna tripla), non ci sarebbe stato alcun `AnalysisProvenance` da cui leggere `toolName`/`toolVersion`/`executionDate`, pur essendo questi valori sempre noti a quel punto (derivano da `toolType` e `executionDate`, i due parametri di `enrich()`, non dal contenuto della struttura).

Risolto allo stesso modo di `residueByPosition`: `RnaModelEnricher.enrich()` costruisce un `AnalysisProvenance` di documento (senza `annotationType`, dato che non si applica a questo livello) **prima** di iterare le coppie, e lo registra sempre in `EnrichedRNASecondaryStructure` tramite `getProvenance()`, indipendentemente da quante interazioni emergano. Verificato in `JsonExporterTest#documentProvenancePresentEvenWithoutAnyInteraction`.

### 6.3 Regole non esprimibili in JSON Schema

Lo schema controlla forma, tipi, enumerazioni e la coerenza `normalizedFamily` ↔ `cisTransOrientation` (per le famiglie note; con `unknown` sono ammessi `cis`, `trans` e `null`). Queste restano verificate a parte (vedi §7, test):

1. **Integrità referenziale**: ogni `firstResidue`/`secondResidue`/elemento di `residues` esiste in `residues[].position`.
2. **Tabella ordinata**: `position` unici, in ordine crescente. Senza riferimento sono minimali (tutti referenziati da un'interazione); con un riferimento sono tutte le posizioni 1…N, senza buchi, anche quelle non referenziate.
3. **Un solo `ResidueId` per posizione**: se l'enricher producesse due `ResidueId` diversi per la stessa `position`, l'exporter **fallisce**, non sceglie (vedi §6.1; mai accaduto nei 54 campioni).
4. **`structure.pdbId` uniforme**: coincide col `pdbId` di ogni `ResidueId` che ne ha uno.
5. **`structure.modelId`/`authAsymId`/`labelAsymId` uniformi**: per costruzione coincidono col `modelId`/`authAsymId` di ogni `ResidueId` referenziato dal documento — assunzione valida sui 54 campioni reali (nessuno multi-catena), da rivedere se un domani un documento multi-catena venisse prodotto (vedi `../open-questions.md`, R8, per il caso RNAML equivalente).
6. **Triple in ordine crescente** e con residui distinti.

### 6.4 Con un riferimento: tabella completa, identità delle istanze, residui non modellati

Con un riferimento mmCIF/PDB (`RnaUnifier.process`, `processLocal`, `parse`, `parseLocal`), la struttura è riallineata sulla sequenza di riferimento e `RnaModelEnricher.enrich(structure, toolType, reference)` costruisce in più `EnrichedRNASecondaryStructure.getReferenceResidues()`: una voce per ogni posizione 1…N del riferimento (chiave = posizione − 1, come `getResidueByPosition()`, che **non cambia significato**: resta la mappa delle sole posizioni con interazioni, da cui dipendono `RnamlExporter` e il resto).

1. **Tabella completa.** `JsonExporter` scrive `residues[]` iterando la tabella del riferimento quando non è vuota, altrimenti `getResidueByPosition()` come prima. Ogni residuo ha le chiavi `position`, `authSeqId` (può essere `null`), `insertionCode`, `residueName`, `labelSeqId`.
2. **Identità delle istanze.** Per le posizioni con interazioni la tabella contiene **la stessa istanza di `ResidueId`** di `getResidueByPosition()` (e quindi delle interazioni): l'indice per identità di §6.1 resta valido e non ci sono duplicati. Per le altre posizioni l'enricher costruisce un nuovo `ResidueId` dal residuo del riferimento (una sola implementazione: `ReferenceReindexer.residueIdBuilder`, la stessa che usa il riallineatore per RNApolis): catena d'autore del riferimento, `authSeqId` e `insertionCode` del riferimento, nome del residuo, `labelSeqId` (la posizione, solo per un mmCIF con sequenza completa) e `labelAsymId`; più `pdbId` da `headerInfo["PDB ID"]` e `modelId` come per gli altri residui del documento.
3. **Non modellati.** Un residuo senza coordinate ha `authSeqId = null`, **senza** il fallback posizione+1 (che vale solo per i residui delle coppie senza riferimento), e ha `labelSeqId`. Si riconosce **solo** così (D-JSON-2): non c'è un campo `modelled`. Con un riferimento PDB non ci sono residui senza coordinate (il file elenca solo quelli con atomi): nessun `authSeqId` è `null` e `labelSeqId` è sempre `null`.
4. **`structure`.** Il residuo rappresentativo resta il primo con interazioni; se non ce ne sono e c'è un riferimento, è il primo della tabella. Per questo, solo con un riferimento e a zero interazioni, `modelId`, `authAsymId` e `labelAsymId` passano da `null` a valorizzati.
5. **Coerenza.** Ogni `firstResidue`/`secondResidue`/elemento di `baseTriples[].residues` esiste in `residues[]` (verificato con 4PLX catena B, mc-annotate e bpnet).

---

## 7. Verifiche eseguite

A differenza della versione 0.1.0 del documento (verificata con script temporanei fuori dal repository), queste verifiche sono ora test JUnit permanenti nel repository:

| Verifica | Dove | Esito |
|---|---|---|
| Ogni chiave sempre presente, `null` esplicito quando assente (basePairs, residues, stackings, baseTriples) | `JsonExporterTest` | passa |
| `modelId`/`authAsymId`/`provenance` solo in `structure`, mai ripetuti altrove | `JsonExporterTest#modelIdAuthAsymIdProvenanceOnlyInStructure` | passa |
| `interChain` assente ovunque | `JsonExporterTest#interChainNeverPresent` | passa |
| `annotationType` assente ovunque | `JsonExporterTest#annotationTypeNeverPresent` | passa |
| `baseTriples[]` con solo `residues`, nessun flag | `JsonExporterTest#baseTriplesHaveNoFlags` | passa |
| Risoluzione di `position` per residui condivisi fra più interazioni | `JsonExporterTest#threePairsSharingAResidue` | passa |
| `""` → `null` per `structure.sequence` | `JsonExporterTest#emptySequenceBecomesNull` | passa |
| `structure.provenance` presente anche a zero interazioni | `JsonExporterTest#documentProvenancePresentEvenWithoutAnyInteraction` | passa |
| `originalLabel` assente ovunque | `JsonExporterTest#originalLabelNeverPresent` | passa |
| Documento esportato valido contro lo schema 2020-12, per **ciascuno dei 54 file campione** (7 tool, tutte le varianti) | `JsonExporterSchemaValidationTest` (parametrizzato, `networknt/json-schema-validator` 1.5.9) | **54/54 validi** (schema 0.5.0) |
| Famiglia `unknown`: lo schema accetta `cis`, `trans` e `null`; per una famiglia nota solo l'orientamento della famiglia; un documento 0.4.0 è rifiutato | `JsonExporterSchemaValidationTest#schemaConstrainsTheOrientationOfKnownFamiliesOnly`, `#schemaRejectsThePreviousVersion` | passa |
| Coppie `unknown` dei 54 campioni: 357, di cui 25 con orientamento (x3dna-DSSR 19, mc-annotate 3, RNAview 3) | `JsonExporterSchemaValidationTest#unknownPairsOfTheSamples` | passa |
| Con un riferimento: 76 righe, posizioni 1…76 senza buchi, 56-58 con `authSeqId` `null` e `labelSeqId` = `position`, `labelAsymId` letto dal file | `JsonExporterReferenceTest#fullTableWithUnmodelledResidues` | passa |
| Con un riferimento ogni posizione delle interazioni esiste in `residues[]` | `JsonExporterReferenceTest#interactionsPointToExistingRows` | passa |
| Senza riferimento: stesse righe di prima, `labelSeqId` e `labelAsymId` `null`, fallback di `authSeqId` | `JsonExporterReferenceTest#withoutReferenceNothingChangesButTheNewNullKeys` | passa |
| Riferimento PDB: tabella 1…73, label `null` | `JsonExporterReferenceTest#pdbReference` | passa |
| Riferimento a zero interazioni: tabella di 76 righe, `modelId`/`authAsymId`/`labelAsymId` dal primo residuo | `JsonExporterReferenceTest#referenceWithoutInteractions` | passa |
| Tabella del riferimento nell'enricher: stessa istanza dove c'è un'interazione, vuota senza riferimento, `pdbId` dall'header | `RnaModelEnricherTest#referenceTableReusesTheInteractionInstances`, `#withoutReferenceTheTableIsEmpty`, `#tableResidueTakesPdbIdFromTheHeader` | passa |
| Documenti con riferimento (mmCIF, PDB, mmCIF senza sequenza, zero interazioni) validi contro lo schema; lo schema richiede le chiavi nuove | `JsonExporterSchemaValidationTest#documentsWithAReferenceAreValid`, `#schemaRequiresTheNewKeys` | passa |
| I tre esempi in `examples/` validi contro lo schema | `JsonExporterSchemaValidationTest#examplesInDocsAreValid` | passa |
| Facciata: JSON con riferimento ha la tabella completa; RNAML invariato | `RnaUnifierReferenceTest#jsonWithReferenceHasTheCompleteTable` | passa |

Esecuzione dell'intera suite: `mvn test` → tutti i test passano.

### Sugli esempi

Gli esempi (`examples/1YMO_A.mcannotate.example.json`, `examples/1YMO_A.x3dna.example.json`) sono il **documento completo** reale prodotto da `JsonExporter` su `1YMO_A` (mc-annotate, e x3dna-DSSR variante *full*), rigenerati con la 0.5.0: rispetto alla 0.4.0 cambia `schemaVersion` e, solo in quello di mc-annotate, il `secondEdge` di tre coppie `unknown`. Il terzo, `examples/4PLX_B.bpnet.reference.example.json`, è l'output bpnet della catena B di 4PLX con il riferimento `4PLX.cif` (catena B, modello 1): 76 righe in `residues[]`, con i residui 56, 57 e 58 senza `authSeqId`. `executionDate` è fissata (`2026-09-19T00:00:00Z` per i primi due, `2026-11-30T00:00:00Z` per il terzo) per riproducibilità (in produzione è l'ora di esecuzione); gli esempi sono rigenerati con l'esportatore reale, con uno script temporaneo non versionato (stessa convenzione della versione 0.1.0 del documento), poi eliminato.

---

## 8. Punti aperti per la revisione

Le questioni sulla provenienza, sull'assetto di `baseTriples[]`/`interChain` e su `originalLabel` sono decise e implementate (D4-D7, D11): `originalLabel` non esiste più, quindi non c'è più un segnaposto da uniformare. È chiuso anche l'`insertionCode` di bpnet (bpnet non salva più `"?"`, il valore è `null`); i codici di inserzione del riferimento sono trattati dal riallineatore con la ricerca esatta (numero, codice) per x3dna-DSSR, mc-annotate, FR3D testuale e Barnaba con mappa; per FR3D JSON la coppia è tenuta solo se il numero non è ambiguo; RNAView e bpnet sono allineati per indice compatto, senza usare il codice. Il vincolo «solo residui referenziati» vale solo senza riferimento: con un riferimento la tabella `residues[]` è completa (§6.4).

Restano aperti — vedi [`../open-questions.md`](../open-questions.md) per il testo completo:

- **Q1** — `authSeqId` non è il numero reale per RNApolis senza riferimento (gli altri sei tool riportano il numero; il più importante: riguarda la correttezza di un valore, non la forma del formato). Con un riferimento, il numero d'autore resta quello del tool per i residui delle interazioni.
- **Barnaba senza catena per residuo** — con un riferimento, `structure.authAsymId` resta `null` per Barnaba: il riallineatore copia la catena del tool e Barnaba non la riporta; solo RNApolis, che non ha identità di residuo, riceve la catena del riferimento. Non affrontato.
- **Non modellati e `authSeqId`** — la decisione D-JSON-2 (nessun campo `modelled`) rende il riconoscimento dei non modellati implicito: un consumatore deve sapere che `authSeqId = null` con `labelSeqId` presente significa «senza coordinate».
- **Q4** — duplicazione fra `header` e i campi promossi; formato di `pdbId` non omogeneo fra tool.
- **R8** — strutture multi-catena: il trattamento è rinviato; nessun campione è multi-catena (vedi §6.3, regola 5).

### Altri rilievi (nessuna azione richiesta ora)

- Il Javadoc di `ResidueId.getPdbId()` dice che solo FR3D lo riporta; lo riporta anche x3dna (variante *full*).
- Il Javadoc di `ExtendedRNASecondaryStructure.canonical` dice "cWW o tWW", ma `BondType.isCanonical()` è vero solo per `cWW`. Non influisce sull'export (`canonical` non è esportato). Risolto (Javadoc corretto: solo cWW).
- **Nessun campione multi-catena**: nessuno dei 54 file è multi-catena, quindi l'assunzione "`structure.modelId`/`authAsymId` uniformi" (§6.3, regola 5) non è esercitata da dati reali, solo dalla sua logica.

---

## 9. Evoluzione e collocazione dei file

- **Versionamento**: `0.1.0` → `0.2.0` (chiavi rimosse/spostate — `interChain`, `annotationType`, `confirmedByTool`, `derivedFromPairs`, `residues[].modelId/authAsymId` spostati in `structure`) → `0.3.0` (`basePairs[].originalLabel` rimossa) → `0.4.0` (aggiunte `structure.labelAsymId` e `residues[].labelSeqId`, `residues[].authSeqId` ammette `null`; con un riferimento `residues[]` ha tutte le posizioni) → `0.5.0` (`cisTransOrientation` ammette `cis`/`trans` anche con famiglia `unknown`). Le prime due versioni erano cambi incompatibili (rimozione/spostamento di chiavi); anche la 0.4.0 è un bump di minore: le chiavi nuove sono additive, ma `schemaVersion` deve viaggiare col documento perché `authSeqId` è ora nullable. La 0.5.0 è un bump di minore: nessuna chiave cambia, si allarga solo l'insieme dei valori ammessi. Da qui in avanti: aggiunta di una chiave o di un valore d'enum = minore (i validatori vecchi con `additionalProperties: false` la rifiuteranno, quindi `schemaVersion` deve viaggiare col documento); rimozione/rinomina/cambio di tipo = maggiore.
- **Chiusura del vocabolario**: `strandOrientation` e `topology` sono enum chiusi perché la sorgente (grammatica mc-annotate) è chiusa. Se un altro tool ne riportasse uno con vocabolario diverso servirebbe un bump di versione, non un valore libero.
- **Collocazione**: questi file stanno in `docs/design/json-export/` (cartella `docs/` alla radice, fuori da `src/` e quindi non impacchettata nel jar). Lo schema resta qui come storico della decisione; `src/main/resources/schema/` (impacchettamento nel jar, uso nei test di validazione a runtime) non esiste: lo schema fa parte della documentazione e non è impacchettato nel jar; `JsonExporterSchemaValidationTest` lo legge direttamente da `docs/`.
