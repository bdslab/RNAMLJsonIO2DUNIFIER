# Proposta di schema JSON per RNA2DUnifier — specifica di design

| | |
|---|---|
| **Stato** | Proposta per revisione — **nessun exporter implementato** |
| **Versione schema** | `0.1.0` (diventa `1.0.0` all'approvazione) |
| **Data** | 2026-09-19 |
| **Base** | `dev` @ `aa2d219` (WP5 #1-#8 + WP4 #9-#13 tutti integrati) |
| **File collegati** | [`rna2dunifier-structure.schema.json`](rna2dunifier-structure.schema.json) (JSON Schema 2020-12), [esempio mc-annotate](examples/1YMO_A.mcannotate.subset.example.json), [esempio x3dna-DSSR](examples/1YMO_A.x3dna.subset.example.json) |

Questo documento è il riferimento principale; lo JSON Schema ne è la trascrizione formale e gli esempi ne sono l'illustrazione. Se i tre divergono, prevale questo documento.

---

## 1. Sintesi delle decisioni

| # | Decisione | Motivo in una riga |
|---|---|---|
| D1 | Un valore non riportato dal tool è **`null` esplicito**; le chiavi non sono mai omesse | forma fissa, validazione stretta, distingue "il tool non lo dice" da "l'exporter ha dimenticato il campo" (§3) |
| D2 | Tabella `residues` separata; le interazioni referenziano i residui per `position` | ogni residuo ha 6 campi e compare in molte interazioni: senza tabella si ripeterebbe ~12 campi per coppia |
| D3 | `pdbId` promosso a `structure.pdbId` | nel modello nasce come voce di `headerInfo` (livello struttura) e l'enricher lo copia in ogni residuo; è uniforme in tutti i campioni |
| D4 | `provenance` **inline** in ogni interazione (rispecchia 1:1 il modello e la richiesta di avere la provenienza su ogni coppia) | costo misurato: ~30% dei byte del documento; alternativa compatta in §8, Q3 |
| D5 | L'exporter è una **proiezione pura**: nessun valore viene calcolato, mappato o normalizzato in fase di export | le regole di fedeltà stanno nei listener/enricher, non in un terzo posto (§3.4) |
| D6 | Unica eccezione D5: `sequence` vuota (`""`) nel modello → `null` in JSON | `""` nel modello significa "non disponibile"; non va mai ricostruita (a differenza del BPSEQ, che riempie con `N`) |

Cinque punti richiedono una decisione del relatore o di Leonardo: **§8 (Q1-Q5)**. Q1 è il più importante perché riguarda la correttezza di un valore.

---

## 2. Inventario completo dei campi del modello

Ricavato leggendo il codice di `dev` (non la documentazione) e confermato eseguendo i 7 parser reali su tutti i 54 file di `src/test/resources/rna-output/`. "Nullabilità effettiva" = cosa può davvero uscire da `RnaModelEnricher`; dove differisce dal tipo Java è indicato.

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
| `originalLabel` | `String` | null | WP5 #1 | `basePairs[].originalLabel` |
| `firstEdge`, `secondEdge` | `String` | null | WP4 #10 | `basePairs[].firstEdge/secondEdge` |
| `strandOrientation` | `String` | null | WP4 #11 | `basePairs[].strandOrientation` |
| `saengerClassification` | `String` | null | WP4 #12 | `basePairs[].saengerClassification` |
| `stackingTopology` | `String` | null | WP4 #13 | `stackings[].topology` |

`BondType` — 14 valori: `UNKNOWN` (`"unknown"`), `STACKING` (`"stacking"`) e le 12 famiglie Leontis-Westhof `cWW tWW cWH tWH cWS tWS cHH tHH cHS tHS cSS tSS`. In JSON si usa `getInfo()`; `STACKING` non compare mai in `basePairs` (quelle interazioni vanno in `stackings`).

### 2.3 `ResidueId` (tutti i campi nullable nel tipo)

| Campo | Tipo Java | Effettiva dopo l'enricher | Introdotto |
|---|---|---|---|
| `pdbId` | `String` | null tranne F e X(full) | WP5 #6 |
| `modelId` | `Integer` | **sempre `1`** (default autorizzato) | WP5 #7, WP4 #9 |
| `authAsymId` | `String` | null per P e B | WP5 #3 |
| `authSeqId` | `Integer` | **mai null** (fallback = posizione+1, vedi Q1) | WP5 #3 |
| `insertionCode` | `String` | `"?"` solo per N, altrimenti null | WP5 #3 |
| `residueName` | `String` | non null nei campioni (fallback = nucleotide normalizzato) | WP5 #5 |

### 2.4 Interazioni e contenitore

| Classe | Campo | Tipo Java | Nullabilità | Introdotto |
|---|---|---|---|---|
| `AnalysisProvenance` | `toolName` | `String` | non null (nome di `ToolType`) | WP5 #1 |
| | `toolVersion` | `String` | null tranne X (variante *pair-only*) | WP5 #1 |
| | `executionDate` | `String` (ISO-8601) | non null, generata a runtime | WP5 #9 |
| | `annotationType` | `String` | non null (`base-pair`/`stacking`/`base-triple`) | WP5 #1 |
| `Interaction` (astratta) | `provenance` | `AnalysisProvenance` | non null | WP5 #1 |
| `BasePairInteraction` | `firstResidue`, `secondResidue` | `ResidueId` | non null | WP5 #1 |
| | `cisTransOrientation` | `String` | null se `unknown` (derivato da `normalizedFamily`) | WP5 #1 |
| | `normalizedFamily` | `BondType` | effettivamente non null | WP5 #1 |
| | `originalLabel`, `firstEdge`, `secondEdge`, `strandOrientation`, `saengerClassification` | `String` | null | WP5 #1, WP4 #10-#12 |
| | `isInterChain()` *(calcolato)* | `Boolean` | tri-stato | WP5 #4 |
| `StackingInteraction` | `firstResidue`, `secondResidue` | `ResidueId` | non null | WP5 #2 |
| | `topology` | `String` | null | WP4 #13 |
| | `isInterChain()` *(calcolato)* | `Boolean` | tri-stato | WP5 #4 |
| `BaseTripleInteraction` | `residues` | `List<ResidueId>` | esattamente 3 | WP5 #8 |
| | `confirmedByTool` | `boolean` | non null (sempre `false` oggi) | WP5 #8 |
| | `derivedFromPairs` | `boolean` | non null (sempre `true` oggi) | WP5 #8 |
| `EnrichedRNASecondaryStructure` | `source`, `basePairInteractions`, `stackingInteractions`, `baseTripleInteractions` | — | liste mai null | WP5 #1 |

---

## 3. Decisione D1: `null` esplicito oppure chiave omessa

### 3.1 La scelta

**Ogni chiave definita dallo schema è sempre presente. Un valore che il tool non riporta è `null`.** Le chiavi non vengono mai omesse. Array e oggetti non sono mai `null` (un elenco vuoto è `[]`, un header vuoto è `{}`).

### 3.2 Perché non l'omissione

1. **Coerenza con la policy "nessun dato inventato".** Il progetto distingue "il tool non lo riporta" (→ `null`) da qualunque valore dedotto. Con l'omissione un consumatore non può distinguere *"il tool non lo riporta"* da *"questa versione dello schema non conosce il campo"* o da *"l'exporter ha un bug e non l'ha scritto"*. Con `null` esplicito la prima situazione è l'unica possibile.
2. **Validazione che cattura i bug dell'exporter.** Con tutte le chiavi in `required`, un campo dimenticato è un errore di schema. Con l'omissione un campo dimenticato è indistinguibile da un `null` legittimo e passa silenziosamente. Verificato: lo schema rifiuta un documento a cui manca `firstEdge` (test negativo, §7).
3. **Forma fissa.** Ogni oggetto ha sempre le stesse chiavi: la deserializzazione in tipi (record Java, classi Jackson/Gson, `dataclass`) non richiede logica per i campi mancanti.
4. **I valori assenti non sono l'eccezione.** Sui 54 campioni reali (§7) i 7 campi opzionali di una coppia sono `null` nel 64% dei casi per Barnaba, 57% RNApolis, 43% FR3D e bpnet, 26-30% mc-annotate e RNAview, 18% x3dna. Con l'omissione i documenti di tool diversi avrebbero forme molto diverse.

### 3.3 Contro-argomenti considerati

| Contro | Risposta |
|---|---|
| Documenti più lunghi | **Misurato** sui 54 documenti (JSON minificato): 2,64 MB con `null` espliciti contro 2,03 MB senza le chiavi nulle, cioè **+30%**. Il documento più grande (Barnaba `3J6B`, 1.829 interazioni) pesa ~825 KB. Costo reale ma modesto in assoluto; lo si paga per i vantaggi 1-3. |
| RNAML/XML omette gli elementi opzionali | Vero, ma è un altro formato con altra semantica di "assente"; l'exporter RNAML avrà la sua convenzione, da decidere nel suo task. Non è un motivo per imporla a JSON. |
| `null` e `false`/`0` si confondono | Non in questo schema: i due booleani di `baseTriples` sono non-null per costruzione; `interChain` è deliberatamente tri-stato (`true`/`false`/`null` = chain non nota) e l'omissione lo renderebbe ambiguo con `false`. |

### 3.4 Regole che ne discendono (per il futuro exporter)

1. **`null`, mai un sostituto.** Mai `""`, `"n/a"`, `"--"`, `"?"`, `0`, `false` al posto di un dato assente. (I marcatori "non applicabile" propri dei tool — `n/a` di RNAview, `--` di x3dna per Saenger — sono già `null` nel modello dal WP4 #12; l'exporter non li vede.)
2. **`""` → `null` solo per `structure.sequence`** (D6): è l'unico punto in cui il modello usa una stringa vuota come "assente". L'exporter **non** deve ricostruire la sequenza dai residui né riempirla con `N` (lo fa il `BpseqExporter`, ma è un comportamento specifico del BPSEQ).
3. **Nessuna trasformazione di valori** (D5): stringhe verbatim (`"1YMO_A"` di FR3D e `"1YMO"` di x3dna restano diversi), nessun cambio di maiuscole, nessuna armonizzazione fra tool.
4. **Difetti noti nel modello non si "sistemano" nell'exporter**: vanno corretti nel listener/enricher (Q1, Q2). Un exporter che li correggesse in silenzio creerebbe due fonti di verità.

### 3.5 Le due eccezioni già presenti nel modello

`modelId` (sempre `1`, deciso il 07/09) e `authSeqId` (fallback posizione+1 quando il tool non lo riporta) sono valori che il modello *produce* invece di lasciare `null`. Il JSON non può distinguerli da un valore riportato dal tool. Per `modelId` è una decisione esplicita; per `authSeqId` è la questione **Q1**.

---

## 4. Struttura del documento

```
{
  "schemaVersion": "0.1.0",
  "structure":   { pdbId, sequence, header{} },
  "residues":    [ { position, modelId, authAsymId, authSeqId, insertionCode, residueName } ],
  "basePairs":   [ { firstResidue, secondResidue, normalizedFamily, cisTransOrientation,
                     firstEdge, secondEdge, strandOrientation, saengerClassification,
                     originalLabel, interChain, provenance{} } ],
  "stackings":   [ { firstResidue, secondResidue, topology, interChain, provenance{} } ],
  "baseTriples": [ { residues[3], confirmedByTool, derivedFromPairs, provenance{} } ]
}
```

Un documento rappresenta **un'analisi di un tool su una struttura**, cioè un `EnrichedRNASecondaryStructure`.

**`position` non è `authSeqId`.** `position` è l'ordinale 1-based interno (`Pair.pos + 1`, lo stesso indice del BPSEQ) ed è la chiave con cui le interazioni puntano alla tabella dei residui; `authSeqId` è il numero di residuo riportato dal tool. Coincidono quando la numerazione è densa a partire da 1 (mc-annotate su 1YMO_A) e **divergono** altrimenti: nell'[esempio x3dna](examples/1YMO_A.x3dna.subset.example.json) `position 21` è il residuo `authSeqId 25`, perché x3dna numera solo i residui che compaiono in `pairs`.

`residues` contiene **solo i residui referenziati da almeno un'interazione**: i residui che non partecipano ad alcuna interazione non hanno un `ResidueId` nel modello e quindi non compaiono (dove il tool fornisce la sequenza, `structure.sequence` li copre tutti).

---

## 5. Specifica campo per campo

Le colonne dei tool usano la legenda del §2. Una riga "tutti" significa che il campo è sempre valorizzato con lo stesso significato.

### 5.1 Radice

| Campo | Tipo | Null? | Descrizione |
|---|---|---|---|
| `schemaVersion` | string (const `"0.1.0"`) | no | versione dello schema |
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

### 5.3 `residues[]`

| Campo | Tipo | Null? | F | V | P | M | B | N | X | Descrizione |
|---|---|---|---|---|---|---|---|---|---|---|
| `position` | integer ≥ 1 | no | ◇ | ◇ | ◇ | ◇ | ◇ | ◇ | ◇ | ordinale interno 1-based; chiave di riferimento delle interazioni |
| `modelId` | integer ≥ 1 | no | ◇ | ◇ | ◇ | ◇ | ◇ | ◇ | ◇ | sempre `1` (unico default inventato autorizzato, relatore 07/09) |
| `authAsymId` | string | sì | ✓ | ✓ | — | ✓ | — | ✓ | ✓ | catena come usata dal tool. F: dall'header `Chain ID` |
| `authSeqId` | integer | no | ◇ | ✓ | ◇ | ✓ | ◇ | ✓ | ✓ | numero di residuo. **◇ = fallback posizione+1, non il numero reale: vedi Q1** |
| `insertionCode` | string | sì | — | — | — | — | — | ✓ | — | solo bpnet, sempre il letterale `"?"` (Q2) |
| `residueName` | string | sì | ✓ | ✓ | ◇ | ✓ | ◇ | ✓ | ✓ | codice grezzo (`"A23"`, `"GTP"`, `"a"` minuscolo di RNAview); per P e B è il nucleotide normalizzato |

### 5.4 `basePairs[]`

| Campo | Tipo | Null? | F | V | P | M | B | N | X | Descrizione |
|---|---|---|---|---|---|---|---|---|---|---|
| `firstResidue`, `secondResidue` | integer ≥ 1 | no | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | `position` nella tabella `residues` |
| `normalizedFamily` | enum | no | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | `cWW tWW cWH tWH cWS tWS cHH tHH cHS tHS cSS tSS unknown`. Edge **riordinati** in forma canonica (`S/W` → `cWS`); l'ordine reale sta in `firstEdge/secondEdge`. `unknown` osservato per V, M, B, X |
| `cisTransOrientation` | enum `cis`/`trans` | sì | ◇ | ◇ | ◇ | ◇ | ◇ | ◇ | ◇ | derivato dal prefisso di `normalizedFamily`; `null` se `unknown`. Ridondante, mantenuto perché nel modello |
| `firstEdge`, `secondEdge` | enum `W`/`H`/`S` | sì | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | edge grezzo per residuo, **non** riordinato (WP4 #10). `null` se il token del tool non è W/H/S (es. mc-annotate `Bs/Bh`) |
| `strandOrientation` | enum `parallel`/`antiparallel` | sì | — | — | — | ✓ | — | — | — | solo mc-annotate |
| `saengerClassification` | string | sì | — | ✓ | — | ✓ | — | — | ✓ | verbatim nel formato del tool: V/M `"XIX"` (V anche `"!(b_s)"`, `"!1H(b_b)"`); X `"19-XIX"`. `n/a` (V) e `--` (X) → `null`. Mai derivato da Leontis-Westhof |
| `originalLabel` | string | sì | — | — | — | — | — | — | ✓ | solo x3dna (`"WC"`, `"Wobble"`, `"Hoogsteen"`…); vedi `"--"` in Q2 |
| `interChain` | boolean | sì | ◇ | ◇ | — | ◇ | — | ◇ | ◇ | `true`/`false` se entrambe le catene sono note, `null` altrimenti (sempre `null` per P e B). Derivato dalle due `authAsymId` |
| `provenance` | object | no | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | vedi 5.7, con `annotationType = "base-pair"` |

### 5.5 `stackings[]`

Solo **V, M, B** producono stacking (verificato nel codice dei listener e sui campioni: F, P, N, X → `[]`).

| Campo | Tipo | Null? | V | M | B | Descrizione |
|---|---|---|---|---|---|---|
| `firstResidue`, `secondResidue` | integer ≥ 1 | no | ✓ | ✓ | ✓ | `position` nella tabella `residues` |
| `topology` | enum `upward`/`downward`/`outward`/`inward` | sì | — | ✓ | — | topologia del singolo stacking (terminologia RNAPDBee); solo mc-annotate, sempre valorizzata sulle sue righe. **Non** è lo stacking coassiale fra eliche (escluso dal relatore) |
| `interChain` | boolean | sì | ◇ | ◇ | — | come in 5.4; per B sempre `null` (nessuna catena) |
| `provenance` | object | no | ✓ | ✓ | ✓ | `annotationType = "stacking"` |

Il codice di Barnaba per lo stacking (`>>`, `<<`, `<>`, `><`) ha una semantica direzionale ma è un vocabolario diverso da RNAPDBee e il WP4 #13 lo ha escluso esplicitamente: `topology` resta `null` per B.

### 5.6 `baseTriples[]`

| Campo | Tipo | Null? | Tool | Descrizione |
|---|---|---|---|---|
| `residues` | array di 3 integer | no | tutti (◇) | tre `position` distinte, in ordine crescente |
| `confirmedByTool` | boolean | no | tutti | `false` sempre oggi: nessun tool riporta triple |
| `derivedFromPairs` | boolean | no | tutti | `true` sempre oggi |
| `provenance` | object | no | tutti | `annotationType = "base-triple"` |

Le triple sono derivate da `RnaModelEnricher.deriveBaseTriples` (residuo con ≥ 2 partner in coppie classificate, non `STACKING`/`unknown`; deduplica sulla terna ordinata). I file Barnaba di solo stacking producono zero triple.

### 5.7 `provenance` (in ogni interazione)

| Campo | Tipo | Null? | Tool | Descrizione |
|---|---|---|---|---|
| `toolName` | enum | no | ◇ tutti | `FR3D RNAVIEW RNAPOLIS MCANNOTATE BARNABA BPNET X3DNA` (nome del `ToolType`, sempre noto) |
| `toolVersion` | string | sì | △ X | verbatim, es. `"DSSR v2.8.1-2026mar12 by xiangjun@x3dna.org"`; solo nella variante *pair-only* di x3dna (top-level `program`) |
| `executionDate` | string `date-time` | no | ◇ | istante UTC ISO-8601 generato dalla pipeline; i test usano l'overload con data esplicita |
| `annotationType` | enum | no | ◇ | `base-pair`/`stacking`/`base-triple`; ridondante con l'array contenitore, ma vincolato ad esso dallo schema |

---

## 6. Regole semantiche non esprimibili in JSON Schema

Lo schema controlla forma, tipi, enumerazioni e la coerenza `normalizedFamily` ↔ `cisTransOrientation` ↔ `annotationType`. Queste restano da verificare in un secondo passo (test dell'exporter):

1. **Integrità referenziale**: ogni `firstResidue`/`secondResidue`/elemento di `residues` esiste in `residues[].position`.
2. **Tabella minimale e ordinata**: `position` unici, in ordine crescente, tutti referenziati.
3. **Un solo `ResidueId` per posizione**: se l'enricher producesse due `ResidueId` diversi per la stessa `position`, l'exporter deve **fallire**, non scegliere. (Mai accaduto nei 54 campioni; è la condizione che rende lossless la tabella.)
4. **`structure.pdbId` uniforme**: coincide col `pdbId` di ogni `ResidueId` che ne ha uno.
5. **Triple in ordine crescente** e con residui distinti.

---

## 7. Verifiche eseguite

Fuori dal repository (script temporanei, non versionati), con i parser e l'enricher **reali**:

| Verifica | Esito |
|---|---|
| Costruito un documento nella forma dello schema per **ognuno dei 54 file campione** (7 tool, tutte le varianti) e validato con JSON Schema 2020-12 | **54/54 validi** |
| Regole semantiche §6 sugli stessi 54 documenti | **0 violazioni** |
| Confronto riga per riga dei due esempi con l'output reale di parser+enricher (residui, famiglie, edge, Saenger, orientamento, topologia, triple, provenienza) | **0 differenze** |
| 15 test negativi (chiave omessa, `""` al posto di `null`, edge `B`, famiglia cis con orientamento trans, stacking in `basePairs`, `annotationType` incoerente, tripla con 2 residui o ripetuti, chiave extra, data malformata, tool sconosciuto, topologia fuori vocabolario, `modelId` null, `position` 0) | **15/15 rifiutati** |

Note:
- `format: date-time` è una asserzione solo se il validatore la abilita (in 2020-12 `format` è per default un'annotazione): con Python serve `FormatChecker` + `rfc3339-validator`. Senza, la data malformata passa.
- **Nessun campione multi-catena**: `interChain = true` non compare in nessuno dei 54 file (tutti i campioni sono a catena singola), quindi il caso `true` è coperto dallo schema ma non da dati reali.
- Ricostruzione della validazione:
  ```
  pip install jsonschema rfc3339-validator
  python -c "import json,sys;from jsonschema import Draft202012Validator as V,FormatChecker as F;s=json.load(open('rna2dunifier-structure.schema.json'));d=json.load(open(sys.argv[1]));e=list(V(s,format_checker=F()).iter_errors(d));print(len(e),'errori');[print(x.message) for x in e]" examples/1YMO_A.mcannotate.subset.example.json
  ```

### Sugli esempi

Sono **sottoinsiemi** di 1YMO_A (mc-annotate: 6 coppie su 30, 3 stacking su 25, 2 triple su 6; x3dna full: 4 coppie su 22, 1 tripla su 6), scelti a mano per coprire i casi interessanti: famiglia `unknown` con tutti gli opzionali `null`, edge non canonici (`S`/`W`), Saenger assente, le 4 topologie, sequenza `null`, `position ≠ authSeqId`. Ogni valore è quello reale del parser; la tabella `residues` contiene esattamente i residui referenziati; `executionDate` è fissata a `2026-09-19T00:00:00Z` per riproducibilità (in produzione è l'ora di esecuzione). Nessun campione contiene insieme `pdbId` e `toolVersion` per x3dna (sono in due varianti diverse), quindi nessun esempio li mostra entrambi non-null. Il documento **completo** di 1YMO_A sarà il golden file del task di implementazione.

---

## 8. Punti aperti per la revisione

### Q1 — `authSeqId` non è il numero reale per FR3D, Barnaba, RNApolis (importante)

Per questi tre tool `authSeqId` non è riportato dal listener ma **derivato come `position + 1`** dal fallback dell'enricher (WP5 #3). Il valore è quindi sbagliato ogni volta che la numerazione reale non parte da 1 o non è densa, e il JSON non può segnalarlo. Evidenza dai campioni:

- **FR3D `2K95_A`**: la prima coppia del file è fra i residui reali **111 e 179** (`seq_id1: "111"`, `seq_id2: "179"`); il modello li rappresenta come `authSeqId` **15 e 31** (rango nella mappa di posizioni). `JSONFr3dListener` imposta sul `ResidueId` solo `residueName`: `seq_id1/2` sono letti soltanto per costruire le posizioni.
- **Barnaba `4PLX_A`**: la sequenza nel file inizia con `G_2_0` (residuo reale **2**); il modello dà `authSeqId = 1` alla prima posizione. Sfasamento già dall'inizio (verificato solo lì; cresce se ci sono salti di numerazione).
- **RNApolis**: il formato `.3db` (dot-bracket + sequenza) non contiene numerazione: il fallback è l'unica possibilità.

Per gli altri quattro tool (V, M, N, X) `authSeqId` è riportato dal tool e corretto.

Opzioni (lo schema JSON è identico nei tre casi):
- **A (consigliata)** — task preliminare all'exporter: far leggere ai listener FR3D e Barnaba il numero di residuo che già ricevono. Per RNApolis lasciare il fallback ma documentato, oppure `null`.
- **B** — esportare com'è e documentare il limite nella descrizione del campo (già fatto in questo documento).
- **C** — aggiungere un flag di origine (`authSeqIdDerived`): modifica al modello e allo schema, non necessaria se si sceglie A.

Nota: l'exporter non deve correggere il valore da sé (regola §3.4.4).

### Q2 — segnaposto dei tool conservati verbatim, in modo incoerente con Saenger

Nel WP4 #12 i marcatori "non applicabile" (`n/a`, `--`) di Saenger sono stati mappati a `null`. Restano invece verbatim:
- `insertionCode = "?"` per bpnet (sempre, su tutti i suoi residui): `?` è il segnaposto "sconosciuto" di mmCIF, non un vero codice di inserzione;
- `originalLabel = "--"` per x3dna sulle coppie senza nome (nell'[esempio x3dna](examples/1YMO_A.x3dna.subset.example.json) è la coppia 5-27).

Consigliata la stessa regola del WP4 #12 (→ `null`), applicata **nel listener/enricher** e non nell'exporter. Per il primo la scelta del WP5 #3 era esplicita ("come da audit"): serve conferma prima di cambiarla. Finché non si decide, il JSON riporta i valori verbatim.

### Q3 — `provenance` inline o promossa a livello di documento

Con un solo tool per documento `toolName`/`toolVersion`/`executionDate` sono identici in ogni interazione, e `annotationType` è già determinato dall'array che la contiene. **Misurato** sui 54 documenti: 135 byte per interazione, il **30% dei byte totali**. Proposta di default: **inline** (D4), perché rispecchia 1:1 `Interaction.getProvenance()` e la richiesta di avere la provenienza su ogni coppia; l'argomento "un domani si fondono tool diversi" è il più debole (oggi ipotetico). L'alternativa è un unico blocco `analysis` a livello di documento (+ regola di export: tutte le interazioni devono avere la stessa provenienza, altrimenti errore): eliminerebbe quel 30%, ma la provenienza per-interazione del modello andrebbe ricostruita in lettura. **Decisione al relatore**: se la dimensione conta più della fedeltà 1:1, scegliere l'alternativa; lo schema cambia solo in `provenance`.

### Q4 — duplicazione fra `header` e i campi promossi; formato di `pdbId`

`header` è verbatim e ripete `PDB ID`/`Tool Version`. Consigliato tenerlo così (lossless, 2 righe di overhead). Inoltre `pdbId` **non** è omogeneo fra tool (`"1YMO_A"` per FR3D, `"1YMO"` per x3dna): coerente con la regola "nessuna normalizzazione", ma un consumatore che unisse documenti di tool diversi dovrà tenerne conto.

### Q5 — `position` 1-based e tabella dei soli residui referenziati

Scelto 1-based per coincidere con l'indice BPSEQ e con la numerazione umana; l'exporter aggiunge 1 a `Pair.pos`. La tabella non include i residui privi di interazioni. Da confermare se l'exporter RNAML avrà bisogno di *tutti* i residui (in tal caso servirebbe la sequenza, che per F, V, X oggi manca — Q1-bis: è una lacuna dei listener, non dell'exporter).

### Altri rilievi (nessuna azione richiesta ora)

- Il Javadoc di `ResidueId.getPdbId()` dice che solo FR3D lo riporta; dal WP5 #6 lo riporta anche x3dna (variante *full*). Da aggiornare in un commit a parte (fuori dallo scope di questo task, che non tocca `src/main`).
- Il Javadoc di `ExtendedRNASecondaryStructure.canonical` dice "cWW o tWW", ma `BondType.isCanonical()` è vero solo per `cWW`. Non influisce sull'export (`canonical` non è esportato).

---

## 9. Evoluzione e collocazione dei file

- **Versionamento**: `0.x` = proposta. Alla prima release `1.0.0`. Da lì: aggiunta di una chiave o di un valore d'enum = minore (i validatori vecchi con `additionalProperties: false` la rifiuteranno, quindi `schemaVersion` deve viaggiare col documento); rimozione/rinomina/cambio di tipo = maggiore.
- **Chiusura del vocabolario**: `strandOrientation` e `topology` sono enum chiusi perché la sorgente (grammatica mc-annotate) è chiusa. Se un altro tool ne riportasse uno con vocabolario diverso servirebbe un bump di versione, non un valore libero.
- **Collocazione**: questi file stanno in `docs/design/json-export/` (cartella `docs/` alla radice, fuori da `src/` e quindi non impacchettata nel jar). Al momento dell'implementazione lo schema approvato verrà **copiato** in `src/main/resources/schema/` per essere impacchettato e usato dai test di validazione; questa copia di design resta come storico della decisione.
