# Schema JSON per RNA2DUnifier — specifica di design

| | |
|---|---|
| **Stato** | **Implementato** — `JsonExporter` (Task 17), su schema approvato dal relatore dopo revisione della proposta 0.1.0; rimozione di `originalLabel` (Task 19) |
| **Versione schema** | `0.3.0` |
| **Data** | 2026-10-13 |
| **Base** | `dev` @ `5aad7cd` (WP5 #1-#8, WP4 #9-#13, Task #16 rimozione `interChain`, Task #17 `JsonExporter`, Task #18 `RnamlExporter` tutti integrati) |
| **File collegati** | [`rna2dunifier-structure.schema.json`](rna2dunifier-structure.schema.json) (JSON Schema 2020-12), [`JsonExporter.java`](../../../src/main/java/it/unicam/cs/bdslab/rna2dunifier/exporter/JsonExporter.java), [esempio mc-annotate](examples/1YMO_A.mcannotate.example.json), [esempio x3dna-DSSR](examples/1YMO_A.x3dna.example.json), test: [`JsonExporterTest`](../../../src/test/java/it/unicam/cs/bdslab/rna2dunifier/exporter/JsonExporterTest.java), [`JsonExporterSchemaValidationTest`](../../../src/test/java/it/unicam/cs/bdslab/rna2dunifier/exporter/JsonExporterSchemaValidationTest.java) |

Questo documento è il riferimento principale; lo JSON Schema ne è la trascrizione formale, `JsonExporter` ne è l'implementazione e gli esempi ne sono l'illustrazione. Se divergono, prevale questo documento.

Questa versione (0.3.0) recepisce le decisioni prese dal relatore dopo la revisione della proposta 0.1.0 (§1), più la rimozione di `originalLabel` decisa in riunione il 07/10/2026 (Task #19, D11), e descrive l'exporter realmente implementato, non più una proposta.

---

## 1. Sintesi delle decisioni

| # | Decisione | Motivo in una riga |
|---|---|---|
| D1 | Un valore non riportato dal tool è **`null` esplicito**; le chiavi non sono mai omesse | forma fissa, validazione stretta, distingue "il tool non lo dice" da "l'exporter ha dimenticato il campo" (§3) |
| D2 | Tabella `residues` separata; le interazioni referenziano i residui per `position` | ogni residuo ha più campi e compare in molte interazioni: senza tabella si ripeterebbero per coppia |
| D3 | `pdbId` promosso a `structure.pdbId` | nel modello nasce come voce di `headerInfo` (livello struttura); è uniforme in tutti i campioni |
| D4 | `modelId`, `authAsymId`, `provenance` promossi a `structure` (non più ripetuti su ogni residuo/interazione) | **decisione del relatore**: un documento è l'analisi di *un* tool su *una* struttura, quindi questi tre valori sono identici su ogni residuo/interazione che il documento contiene; ripeterli è puro overhead. Sostituisce D4 della proposta 0.1.0 (provenienza inline), che risolveva Q3 nella direzione opposta |
| D5 | `annotationType` **eliminato** da `provenance` | era l'unico modo di distinguere coppia/stacking/tripla quando la provenienza era ripetuta ovunque; con la provenienza a livello di documento (D4) l'informazione è già implicita nell'array che contiene l'interazione, quindi il campo è puramente ridondante |
| D6 | `baseTriples[]` non porta più `confirmedByTool`/`derivedFromPairs` | **decisione del relatore**: in JSON le triple si includono senza flag, perché sono *sempre* derivate per costruzione (nessun tool supportato le riporta); il flag non distinguerebbe mai nulla finché resta così |
| D7 | `interChain` **rimosso** da `basePairs[]`/`stackings[]` | Task #16: il relatore ha deciso di eliminare il concetto intra/inter-catena dal modello dati, in nessun formato di export |
| D8 | L'exporter è una **proiezione pura**: nessun valore viene calcolato, mappato o normalizzato in fase di export | le regole di fedeltà stanno nei listener/enricher, non in un terzo posto (§3.4) |
| D9 | Unica eccezione D8: `sequence` vuota (`""`) nel modello → `null` in JSON | `""` nel modello significa "non disponibile"; non va mai ricostruita (a differenza del BPSEQ, che riempie con `N`) |
| D10 | Risoluzione di `position` per riferimento (`IdentityHashMap`), non per uguaglianza di valore | `ResidueId` non definisce `equals()`/`hashCode()`; `RnaModelEnricher` ora riusa la stessa istanza per ogni posizione invece di ricalcolarla ad ogni occorrenza (vedi §6.1) — scelto al posto di aggiungere `equals()`/`hashCode()` al modello |
| D11 | `originalLabel` **rimosso del tutto** dal modello Java e da entrambi i formati di export | **decisione del relatore (07/10/2026, Task #19)**: valorizzato solo da x3dna-DSSR (`"WC"`, `"Wobble"`, `"Hoogsteen"`…, spesso comunque `null`), sempre `null` per gli altri 6 tool su 7: non giustifica la complessità di mantenerlo. Non era mai stato scritto in RNAML (nessuno slot nativo, §6 del design RNAML); qui sparisce anche dal JSON e dal modello a monte |

Le decisioni D4-D7 chiudono i punti **Q3** e l'assetto di `baseTriples[]`/`interChain` già discussi in [`../open-questions.md`](../open-questions.md); D11 chiude la parte di **Q2** relativa a `originalLabel` (l'altra parte, l'`insertionCode` di bpnet, resta aperta — non toccata da questo task). Restano aperti, non toccati da questo task: **Q1** (`authSeqId` non reale per FR3D/Barnaba/RNApolis), **Q2** (per la parte residua: `insertionCode = "?"` di bpnet), **Q4** (duplicazione `header`/formato `pdbId`), **Q5** (confermato, invariato) — vedi quel documento.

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

| Campo | Tipo Java | Nullabilità | Introdotto | Destinazione nel JSON |
|---|---|---|---|---|
| `pos1`, `pos2` | `int` | — | originale | `firstResidue` / `secondResidue` (= `pos + 1`) |
| `type` | `BondType` | effettivamente non null | originale | `normalizedFamily` (o `stackings[]` se `STACKING`) |
| `nucleotide1`, `nucleotide2` | `String` | null | originale | **non esportati**: assorbiti da `residues[].residueName` (grezzo) e `structure.sequence` (normalizzata) |
| `residue1`, `residue2` | `ResidueId` | null | WP5 #3/#5 | tabella `residues` |
| `firstEdge`, `secondEdge` | `String` | null | WP4 #10 | `basePairs[].firstEdge/secondEdge` |
| `strandOrientation` | `String` | null | WP4 #11 | `basePairs[].strandOrientation` |
| `saengerClassification` | `String` | null | WP4 #12 | `basePairs[].saengerClassification` |
| `stackingTopology` | `String` | null | WP4 #13 | `stackings[].topology` |

`BondType` — 14 valori: `UNKNOWN` (`"unknown"`), `STACKING` (`"stacking"`) e le 12 famiglie Leontis-Westhof `cWW tWW cWH tWH cWS tWS cHH tHH cHS tHS cSS tSS`. In JSON si usa `getInfo()`; `STACKING` non compare mai in `basePairs` (quelle interazioni vanno in `stackings`).

`originalLabel` (valorizzato solo da x3dna-DSSR, dal campo grezzo `"name"`) è stato **rimosso del tutto** dal Task #19 (D11): non esiste più né su `Pair` né altrove nel modello.

### 2.3 `ResidueId` (tutti i campi nullable nel tipo)

| Campo | Tipo Java | Effettiva dopo l'enricher | Introdotto |
|---|---|---|---|
| `pdbId` | `String` | null tranne F e X(full) | WP5 #6 |
| `modelId` | `Integer` | **sempre `1`** (default autorizzato) | WP5 #7, WP4 #9 |
| `authAsymId` | `String` | null per P e B | WP5 #3 |
| `authSeqId` | `Integer` | **mai null** (fallback = posizione+1, vedi Q1) | WP5 #3 |
| `insertionCode` | `String` | `"?"` solo per N, altrimenti null | WP5 #3 |
| `residueName` | `String` | non null nei campioni (fallback = nucleotide normalizzato) | WP5 #5 |

`ResidueId` non definisce `equals()`/`hashCode()` (identità per riferimento, di default): vedi §6.1 per come l'exporter risolve comunque `position` in modo affidabile senza introdurli.

### 2.4 Interazioni e contenitore

| Classe | Campo | Tipo Java | Nullabilità | Introdotto |
|---|---|---|---|---|
| `AnalysisProvenance` | `toolName` | `String` | non null (nome di `ToolType`) | WP5 #1 |
| | `toolVersion` | `String` | null tranne X (variante *pair-only*) | WP5 #1 |
| | `executionDate` | `String` (ISO-8601) | non null, generata a runtime | WP5 #9 |
| | `annotationType` | `String` | nullable; usato solo per le tre `AnalysisProvenance` per-interazione interne all'enricher, **non esportato** (D5) | WP5 #1, Task #17 |
| `Interaction` (astratta) | `provenance` | `AnalysisProvenance` | non null | WP5 #1 |
| `BasePairInteraction` | `firstResidue`, `secondResidue` | `ResidueId` | non null | WP5 #1 |
| | `cisTransOrientation` | `String` | null se `unknown` (derivato da `normalizedFamily`) | WP5 #1 |
| | `normalizedFamily` | `BondType` | effettivamente non null | WP5 #1 |
| | `firstEdge`, `secondEdge`, `strandOrientation`, `saengerClassification` | `String` | null | WP5 #1, WP4 #10-#12 |
| `StackingInteraction` | `firstResidue`, `secondResidue` | `ResidueId` | non null | WP5 #2 |
| | `topology` | `String` | null | WP4 #13 |
| `BaseTripleInteraction` | `residues` | `List<ResidueId>` | esattamente 3 | WP5 #8 |
| | `confirmedByTool` | `boolean` | non null (sempre `false` oggi); **non esportato** (D6) | WP5 #8 |
| | `derivedFromPairs` | `boolean` | non null (sempre `true` oggi); **non esportato** (D6) | WP5 #8 |
| `EnrichedRNASecondaryStructure` | `source`, `basePairInteractions`, `stackingInteractions`, `baseTripleInteractions` | — | liste mai null | WP5 #1 |
| | `residueByPosition` | `SortedMap<Integer,ResidueId>` | mai `null` (può essere vuota) | Task #17 |
| | `provenance` | `AnalysisProvenance` | **mai null**, anche a zero interazioni (vedi §6.1) | Task #17 |

`isInterChain()` su `BasePairInteraction`/`StackingInteraction` e `BasePairInteraction.computeInterChain()` sono stati rimossi dal Task #16 (D7): non compaiono più nel modello, non solo nell'export.

`residueByPosition` e `provenance` (a livello di `EnrichedRNASecondaryStructure`, non di singola interazione) sono le due aggiunte additive del Task #17, descritte in dettaglio al §6.1: la prima è ciò che rende possibile costruire `residues[]` e risolvere `position` nelle interazioni; la seconda è ciò che popola `structure.provenance`.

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

1. **`null`, mai un sostituto.** Mai `""`, `"n/a"`, `"--"`, `"?"`, `0`, `false` al posto di un dato assente. (I marcatori "non applicabile" propri dei tool — `n/a` di RNAview, `--` di x3dna per Saenger — sono già `null` nel modello dal WP4 #12; l'exporter non li vede.)
2. **`""` → `null` solo per `structure.sequence`** (D9): è l'unico punto in cui il modello usa una stringa vuota come "assente". L'exporter **non** ricostruisce la sequenza dai residui né la riempie con `N` (lo fa il `BpseqExporter`, ma è un comportamento specifico del BPSEQ). Verificato in `JsonExporterTest#emptySequenceBecomesNull`.
3. **Nessuna trasformazione di valori** (D8): stringhe verbatim (`"1YMO_A"` di FR3D e `"1YMO"` di x3dna restano diversi), nessun cambio di maiuscole, nessuna armonizzazione fra tool.
4. **Difetti noti nel modello non si "sistemano" nell'exporter**: vanno corretti nel listener/enricher, non qui (Q1, Q2 in [`open-questions.md`](../open-questions.md), entrambi ancora aperti). Un exporter che li correggesse in silenzio creerebbe due fonti di verità.

### 3.5 Le due eccezioni già presenti nel modello

`modelId` (sempre `1`, deciso il 07/09) e `authSeqId` (fallback posizione+1 quando il tool non lo riporta) sono valori che il modello *produce* invece di lasciare `null`. Il JSON non può distinguerli da un valore riportato dal tool. Per `modelId` è una decisione esplicita; per `authSeqId` è la questione **Q1**, ancora aperta.

---

## 4. Struttura del documento

```
{
  "schemaVersion": "0.3.0",
  "structure":   { pdbId, sequence, header{}, modelId, authAsymId, provenance{} },
  "residues":    [ { position, authSeqId, insertionCode, residueName } ],
  "basePairs":   [ { firstResidue, secondResidue, normalizedFamily, cisTransOrientation,
                     firstEdge, secondEdge, strandOrientation, saengerClassification } ],
  "stackings":   [ { firstResidue, secondResidue, topology } ],
  "baseTriples": [ { residues[3] } ]
}
```

Un documento rappresenta **un'analisi di un tool su una struttura**, cioè un `EnrichedRNASecondaryStructure`. `modelId`, `authAsymId` e `provenance` vivono **solo** in `structure` (D4): non sono mai ripetuti altrove nel documento.

**`position` non è `authSeqId`.** `position` è l'ordinale 1-based interno (`Pair.pos + 1`, lo stesso indice del BPSEQ) ed è la chiave con cui le interazioni puntano alla tabella dei residui; `authSeqId` è il numero di residuo riportato dal tool. Coincidono quando la numerazione è densa a partire da 1 e **divergono** altrimenti: nell'[esempio x3dna](examples/1YMO_A.x3dna.example.json) `position 11` è il residuo `authSeqId 15`, perché x3dna numera solo i residui che compaiono in `pairs`.

`residues` contiene **solo i residui referenziati da almeno un'interazione**: i residui che non partecipano ad alcuna interazione non hanno un `ResidueId` nel modello e quindi non compaiono (dove il tool fornisce la sequenza, `structure.sequence` li copre tutti).

---

## 5. Specifica campo per campo

Le colonne dei tool usano la legenda del §2. Una riga "tutti" significa che il campo è sempre valorizzato con lo stesso significato.

### 5.1 Radice

| Campo | Tipo | Null? | Descrizione |
|---|---|---|---|
| `schemaVersion` | string (const `"0.3.0"`) | no | versione dello schema |
| `structure` | object | no | vedi 5.2 |
| `residues` | array | no (può essere `[]`) | tabella residui, ordinata per `position` crescente, `position` unici |
| `basePairs` | array | no | interazioni non-stacking, nell'ordine prodotto dal parser |
| `stackings` | array | no | interazioni di stacking; `[]` per F, P, N, X |
| `baseTriples` | array | no | triple derivate |

### 5.2 `structure`

| Campo | Tipo | Null? | F | V | P | M | B | N | X | Descrizione |
|---|---|---|---|---|---|---|---|---|---|---|
| `pdbId` | string | sì | ✓ | — | — | — | — | — | △ | valore verbatim di `headerInfo["PDB ID"]`. F: `"1YMO_A"` (id con suffisso catena); X: `"1YMO"`, solo nella variante JSON *full* (`metadata.str_id`) |
| `sequence` | string | sì | — | — | ✓ | ✓ | ✓ | ✓ | — | `sequence[position-1]` è il nucleotide in `position`; `null` se il tool non la fornisce |
| `header` | object<string,string> | no | ✓ | — | ✓ | — | ✓ | — | ✓ | copia verbatim di `headerInfo`. Duplica di proposito `PDB ID` (già in `pdbId`) e `Tool Version` (già in `provenance.toolVersion`) per essere lossless (Q4) |
| `modelId` | integer | sì | ◇ | ◇ | ◇ | ◇ | ◇ | ◇ | ◇ | **promosso qui da `residues[].modelId` (D4)**. Sempre `1` (unico default inventato autorizzato, relatore 07/09); `null` solo se il documento non ha alcuna interazione |
| `authAsymId` | string | sì | ✓ | ✓ | — | ✓ | — | ✓ | ✓ | **promosso qui da `residues[].authAsymId` (D4)**. `null` per Barnaba/RNApolis o se il documento non ha alcuna interazione |
| `provenance` | object | no | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | **promosso qui dalle interazioni (D4)**; vedi 5.6. Sempre presente, anche a zero interazioni (§6.1) |

### 5.3 `residues[]`

| Campo | Tipo | Null? | F | V | P | M | B | N | X | Descrizione |
|---|---|---|---|---|---|---|---|---|---|---|
| `position` | integer ≥ 1 | no | ◇ | ◇ | ◇ | ◇ | ◇ | ◇ | ◇ | ordinale interno 1-based; chiave di riferimento delle interazioni |
| `authSeqId` | integer | no | ◇ | ✓ | ◇ | ✓ | ◇ | ✓ | ✓ | numero di residuo. **◇ = fallback posizione+1, non il numero reale: vedi Q1** |
| `insertionCode` | string | sì | — | — | — | — | — | ✓ | — | solo bpnet, sempre il letterale `"?"` (Q2) |
| `residueName` | string | sì | ✓ | ✓ | ◇ | ✓ | ◇ | ✓ | ✓ | codice grezzo (`"A23"`, `"GTP"`, `"a"` minuscolo di RNAview); per P e B è il nucleotide normalizzato |

`modelId` e `authAsymId` **non** compaiono più qui (D4): sono in `structure` (5.2).

### 5.4 `basePairs[]`

| Campo | Tipo | Null? | F | V | P | M | B | N | X | Descrizione |
|---|---|---|---|---|---|---|---|---|---|---|
| `firstResidue`, `secondResidue` | integer ≥ 1 | no | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | `position` nella tabella `residues` |
| `normalizedFamily` | enum | no | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | `cWW tWW cWH tWH cWS tWS cHH tHH cHS tHS cSS tSS unknown`. Edge **riordinati** in forma canonica (`S/W` → `cWS`); l'ordine reale sta in `firstEdge/secondEdge`. `unknown` osservato per V, M, B, X |
| `cisTransOrientation` | enum `cis`/`trans` | sì | ◇ | ◇ | ◇ | ◇ | ◇ | ◇ | ◇ | derivato dal prefisso di `normalizedFamily`; `null` se `unknown`. Ridondante, mantenuto perché nel modello |
| `firstEdge`, `secondEdge` | enum `W`/`H`/`S` | sì | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | edge grezzo per residuo, **non** riordinato (WP4 #10). `null` se il token del tool non è W/H/S (es. mc-annotate `Bs/Bh`) |
| `strandOrientation` | enum `parallel`/`antiparallel` | sì | — | — | — | ✓ | — | — | — | solo mc-annotate |
| `saengerClassification` | string | sì | — | ✓ | — | ✓ | — | — | ✓ | verbatim nel formato del tool: V/M `"XIX"` (V anche `"!(b_s)"`, `"!1H(b_b)"`); X `"19-XIX"`. `n/a` (V) e `--` (X) → `null`. Mai derivato da Leontis-Westhof |

`interChain` (D7) e `provenance` (D4) **non** compaiono più qui: il primo è stato rimosso dal modello (Task #16), il secondo è in `structure` (5.2). `originalLabel` **non esiste più da nessuna parte** (D11, Task #19): non è stato spostato, è stato eliminato dal modello.

### 5.5 `stackings[]`

Solo **V, M, B** producono stacking (verificato nel codice dei listener e sui campioni: F, P, N, X → `[]`).

| Campo | Tipo | Null? | V | M | B | Descrizione |
|---|---|---|---|---|---|---|
| `firstResidue`, `secondResidue` | integer ≥ 1 | no | ✓ | ✓ | ✓ | `position` nella tabella `residues` |
| `topology` | enum `upward`/`downward`/`outward`/`inward` | sì | — | ✓ | — | topologia del singolo stacking (terminologia RNAPDBee); solo mc-annotate, sempre valorizzata sulle sue righe. **Non** è lo stacking coassiale fra eliche (escluso dal relatore) |

Il codice di Barnaba per lo stacking (`>>`, `<<`, `<>`, `><`) ha una semantica direzionale ma è un vocabolario diverso da RNAPDBee e il WP4 #13 lo ha escluso esplicitamente: `topology` resta `null` per B. `interChain` e `provenance` non compaiono più qui (D7, D4; vedi 5.4).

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

`RnaModelEnricher.enrich()` costruisce già internamente una mappa posizione → `ResidueId` (`residueByPosition`, 0-based, la stessa indicizzazione di `Pair.pos1/pos2`) per derivare le triple (WP5 #8); prima del Task #17 restava una variabile locale, scartata a fine metodo. Il Task #17 la espone come campo di `EnrichedRNASecondaryStructure` (`getResidueByPosition()`), insieme a `getProvenance()` per la provenienza di documento (§5.6).

**Il problema**: `resolveResidueId()` crea una **nuova istanza** di `ResidueId` ad ogni chiamata, e la vecchia implementazione (`residueByPosition.putIfAbsent(...)` dopo aver già chiamato `resolveResidueId` per entrambi i lati di ogni coppia) significava che solo la *prima* coppia a referenziare una data posizione lasciava la propria istanza nella mappa: ogni coppia successiva che referenzia la stessa posizione costruisce comunque una nuova `ResidueId`, con gli stessi valori ma **un riferimento diverso** da quello nella mappa. `ResidueId` non definisce `equals()`/`hashCode()` (identità di default), quindi una `Map<ResidueId,Integer>` costruita per uguaglianza di valore non avrebbe funzionato, e una basata sul riferimento avrebbe fallito silenziosamente per ogni occorrenza successiva alla prima.

**La soluzione scelta**: `RnaModelEnricher.enrich()` ora usa `residueByPosition.computeIfAbsent(pos, p -> resolveResidueId(...))` invece di risolvere sempre e poi tentare l'inserimento. La prima coppia che tocca una posizione calcola e registra la sua `ResidueId`; ogni coppia successiva che referenzia la stessa posizione **riusa quella stessa istanza** (il lambda passato a `computeIfAbsent` non viene nemmeno invocato) invece di calcolarne una equivalente-ma-diversa. Il risultato: per ogni posizione, *tutte* le interazioni che la referenziano condividono esattamente lo stesso oggetto `ResidueId` — anche quello restituito da `getResidueByPosition()`.

Questo rende `residueByPosition` un indice inverso affidabile **per riferimento**: `JsonExporter` costruisce un `IdentityHashMap<ResidueId,Integer>` da `residueByPosition` (chiave = istanza di `ResidueId`, valore = `position` 1-based) e lo usa per risolvere `firstResidue`/`secondResidue`/`residues[]` di ogni interazione. Se una `ResidueId` referenziata da un'interazione non fosse trovata in questo indice (un bug di modellazione, non un problema di dati del tool), l'exporter **fallisce** con `IllegalStateException` invece di scegliere un valore — stessa filosofia della regola semantica "un solo `ResidueId` per posizione" già nella proposta 0.1.0.

**Alternativa scartata**: aggiungere `equals()`/`hashCode()` a `ResidueId` basati sui campi, e usare una `HashMap` ordinaria. Scartata perché: (a) richiede di fidarsi che due `ResidueId` con campi uguali rappresentino davvero lo stesso residuo in *ogni* caso futuro, un'assunzione che la soluzione scelta non deve fare; (b) `equals()`/`hashCode()` sul modello avrebbero un raggio d'azione più ampio di questo solo problema (qualunque futuro codice che mettesse `ResidueId` in un `Set` o lo confrontasse erediterebbe quella semantica, voluta o no); (c) la soluzione scelta risolve il problema alla radice (un'unica istanza per posizione) invece di aggirarlo a valle.

Verificato in `JsonExporterTest#threePairsSharingAResidue`: due coppie di basi e uno stacking che condividono due residui su tre risolvono tutti alla stessa `position`.

### 6.2 Provenienza di documento anche a zero interazioni

`structure.provenance` (§5.6) deve essere sempre presente, ma prima del Task #17 un `AnalysisProvenance` esisteva solo agganciato a un'interazione (`Interaction.getProvenance()`): se una struttura non avesse alcuna interazione (nessuna coppia, nessuno stacking, nessuna tripla), non ci sarebbe stato alcun `AnalysisProvenance` da cui leggere `toolName`/`toolVersion`/`executionDate`, pur essendo questi valori sempre noti a quel punto (derivano da `toolType` e `executionDate`, i due parametri di `enrich()`, non dal contenuto della struttura).

Risolto allo stesso modo di `residueByPosition`: `RnaModelEnricher.enrich()` costruisce un `AnalysisProvenance` di documento (senza `annotationType`, dato che non si applica a questo livello) **prima** di iterare le coppie, e lo registra sempre in `EnrichedRNASecondaryStructure` tramite `getProvenance()`, indipendentemente da quante interazioni emergano. Verificato in `JsonExporterTest#documentProvenancePresentEvenWithoutAnyInteraction`.

### 6.3 Regole non esprimibili in JSON Schema

Lo schema controlla forma, tipi, enumerazioni e la coerenza `normalizedFamily` ↔ `cisTransOrientation`. Queste restano verificate a parte (vedi §7, test):

1. **Integrità referenziale**: ogni `firstResidue`/`secondResidue`/elemento di `residues` esiste in `residues[].position`.
2. **Tabella minimale e ordinata**: `position` unici, in ordine crescente, tutti referenziati.
3. **Un solo `ResidueId` per posizione**: se l'enricher producesse due `ResidueId` diversi per la stessa `position`, l'exporter **fallisce**, non sceglie (vedi §6.1; mai accaduto nei 54 campioni).
4. **`structure.pdbId` uniforme**: coincide col `pdbId` di ogni `ResidueId` che ne ha uno.
5. **`structure.modelId`/`authAsymId` uniformi**: per costruzione coincidono col `modelId`/`authAsymId` di ogni `ResidueId` referenziato dal documento — assunzione valida sui 54 campioni reali (nessuno multi-catena), da rivedere se un domani un documento multi-catena venisse prodotto (vedi `../open-questions.md`, R8, per il caso RNAML equivalente).
6. **Triple in ordine crescente** e con residui distinti.

---

## 7. Verifiche eseguite

A differenza della proposta 0.1.0 (verificata con script temporanei fuori dal repository), queste verifiche sono ora test JUnit permanenti nel repository:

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
| `originalLabel` assente ovunque (Task #19) | `JsonExporterTest#originalLabelNeverPresent` | passa |
| Documento esportato valido contro lo schema 2020-12, per **ciascuno dei 54 file campione** (7 tool, tutte le varianti) | `JsonExporterSchemaValidationTest` (parametrizzato, `networknt/json-schema-validator` 1.5.9) | **54/54 validi** |

Esecuzione dell'intera suite: `mvn test` → tutti i test passano (vedi commit).

### Sugli esempi

I due esempi (`examples/1YMO_A.mcannotate.example.json`, `examples/1YMO_A.x3dna.example.json`) sono ora il **documento completo** reale prodotto da `JsonExporter` su `1YMO_A` (mc-annotate, e x3dna-DSSR variante *full*) — non più un sottoinsieme scelto a mano come nella proposta 0.1.0: è l'output reale del generatore, rigenerabile in qualunque momento. `executionDate` è fissata a `2026-09-19T00:00:00Z` per riproducibilità (in produzione è l'ora di esecuzione); gli esempi sono stati rigenerati con uno script temporaneo non versionato (stessa convenzione della proposta 0.1.0), poi eliminato.

---

## 8. Punti aperti per la revisione

I punti **Q3** (provenienza) e l'assetto di `baseTriples[]`/`interChain` sono stati decisi dal relatore e sono ora implementati (D4-D7, §1): non sono più aperti. La parte di **Q2** relativa a `originalLabel` è stata chiusa dal Task #19 (D11): il campo non esiste più, quindi non c'è più un segnaposto da uniformare.

Restano aperti, non toccati da questo task — vedi [`../open-questions.md`](../open-questions.md) per il testo completo:

- **Q1** — `authSeqId` non è il numero reale per FR3D, Barnaba, RNApolis (il più importante: riguarda la correttezza di un valore, non la forma del formato).
- **Q2** — per la parte residua: `insertionCode = "?"` per bpnet, conservato verbatim in modo incoerente con la regola già applicata a Saenger (la parte relativa a `originalLabel = "--"` di x3dna è chiusa, D11: il campo non esiste più).
- **Q4** — duplicazione fra `header` e i campi promossi; formato di `pdbId` non omogeneo fra tool.
- **Q5** — `position` 1-based e tabella dei soli residui referenziati: confermato, invariato da questa revisione.

### Altri rilievi (nessuna azione richiesta ora)

- Il Javadoc di `ResidueId.getPdbId()` dice che solo FR3D lo riporta; dal WP5 #6 lo riporta anche x3dna (variante *full*). Da aggiornare in un commit a parte.
- Il Javadoc di `ExtendedRNASecondaryStructure.canonical` dice "cWW o tWW", ma `BondType.isCanonical()` è vero solo per `cWW`. Non influisce sull'export (`canonical` non è esportato). Risolto nel task #27 (Javadoc corretto: solo cWW).
- **Nessun campione multi-catena**: nessuno dei 54 file è multi-catena, quindi l'assunzione "`structure.modelId`/`authAsymId` uniformi" (§6.3, regola 5) non è esercitata da dati reali, solo dalla sua logica.

---

## 9. Evoluzione e collocazione dei file

- **Versionamento**: `0.1.0` → `0.2.0` (Task #17: chiavi rimosse/spostate — `interChain`, `annotationType`, `confirmedByTool`, `derivedFromPairs`, `residues[].modelId/authAsymId` spostati in `structure`) → `0.3.0` (Task #19: `basePairs[].originalLabel` rimossa). Entrambi cambi incompatibili (rimozione/spostamento di chiavi), da qui i bump di minore anziché patch. Da qui in avanti: aggiunta di una chiave o di un valore d'enum = minore (i validatori vecchi con `additionalProperties: false` la rifiuteranno, quindi `schemaVersion` deve viaggiare col documento); rimozione/rinomina/cambio di tipo = maggiore.
- **Chiusura del vocabolario**: `strandOrientation` e `topology` sono enum chiusi perché la sorgente (grammatica mc-annotate) è chiusa. Se un altro tool ne riportasse uno con vocabolario diverso servirebbe un bump di versione, non un valore libero.
- **Collocazione**: questi file stanno in `docs/design/json-export/` (cartella `docs/` alla radice, fuori da `src/` e quindi non impacchettata nel jar). Lo schema resta qui come storico della decisione; `src/main/resources/schema/` (impacchettamento nel jar, uso nei test di validazione a runtime) non è stato creato in questo task — `JsonExporterSchemaValidationTest` legge lo schema direttamente da `docs/` — e resta da valutare se farlo in un task successivo.
