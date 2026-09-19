# Proposta di mapping RNAML per RNA2DUnifier — specifica di design

| | |
|---|---|
| **Stato** | Proposta per revisione — **nessun exporter implementato**, **nessuna validazione contro il DTD** (non disponibile) |
| **Versione mapping** | `0.1.0` |
| **Data** | 2026-09-19 |
| **Base** | `dev` @ `148a01c` (include il design JSON del Task 14) |
| **Inventario dei campi** | quello del [Task 14, §2](../json-export/json-schema-spec.md#2-inventario-completo-dei-campi-del-modello), riusato senza modifiche |
| **File collegati** | fac-simile [mc-annotate](examples/1YMO_A.mcannotate.subset.example.rnaml.xml) e [x3dna-DSSR](examples/1YMO_A.x3dna.subset.example.rnaml.xml), stessi dati degli [esempi JSON](../json-export/examples/); punti aperti in [`../open-questions.md`](../open-questions.md) |

Formato di riferimento: RNAML (Waugh et al. 2002, *RNA* 8:707-717). Se questo documento e i fac-simile divergono, prevale questo documento.

**Avvertenza principale.** Il DTD originale non è stato consultato. Ogni nome di elemento, ogni annidamento e ogni valore in questo documento ha uno **stato di verifica** dichiarato (§1). Tutto ciò che non è verificato è marcato `[H]` (ipotesi) e raccolto in [`open-questions.md`](../open-questions.md), punto R1.

---

## 1. Cosa è verificato e cosa no

### 1.1 Le fonti

| Fonte | Cosa fornisce | Limite |
|---|---|---|
| **Figura 1 e testo del paper** (dal brief del Task 15) | nomi dei contenitori (`rnaml`, `molecule`, `interactions`, `str-annotation`, `base-pair`, `base-triple`, `base-stack`, `analysis`, `database-entry`…); un base-id richiede molecola + modello + posizione; `base-pair` descrive edge, orientamento del legame glicosidico e del filamento locale, geometria complessiva; esistono meccanismi generali di commento/attributo e l'elemento `analysis` | non mostra la struttura interna degli elementi |
| **Writer RNAML di RNAView** — [`src/rnaxml-new.c`](https://github.com/rcsb/RNAView/blob/master/src/rnaxml-new.c), repo `rcsb/RNAView`, ramo `master`, scaricato il 2026-09-19 (sha256 `fcce526a…`), letto e verificato con `grep` sul file grezzo | **nuova in questa sessione.** Il codice di un'implementazione reale che *scrive* RNAML: mostra quali elementi e attributi emette e come li annida | è **un writer, non il DTD**: non dice cosa è obbligatorio, l'ordine ammesso, i valori consentiti, né nulla sugli elementi che non emette (es. `base-triple`, `base-stack`, `analysis`) |
| DTD originale (2002) | — | **non recuperabile come testo**; ricerche web fatte in questa sessione (DTD, `base-id-5p`, `bond-orientation`) non lo trovano |

Le ipotesi di partenza del brief (RNA2Dconverter e una sintesi terza) sono state confrontate col writer di RNAView: sui punti che il writer copre coincidono, tranne il vocabolario di `bond-orientation` (§1.3, V6).

### 1.2 Legenda degli stati (usata in tutto il documento e nei fac-simile)

| Tag | Significato |
|---|---|
| **[W]** | elemento/attributo emesso dal writer reale di RNAView: esistenza e annidamento **visti**, DTD non visto |
| **[F]** | nome preso dalla Figura 1 del paper; struttura interna **non** verificata |
| **[H]** | ipotesi di lavoro, non verificata (nomi scelti dal redattore) |
| **[X]** | nessuno slot nativo noto: il valore viaggia nell'attributo `comment` strutturato (§7) |
| **[S]** | codificato dalla struttura del documento (dove sta un elemento), senza scrivere un valore |

### 1.3 Cosa mostra il writer di RNAView (fatti verificati)

- **V1** — intestazione `<?xml version="1.0"?>`, `<!DOCTYPE rnaml SYSTEM "rnaml.dtd">`, radice `<rnaml version="1.0">`.
- **V2** — `molecule` compare **direttamente sotto `rnaml`**, senza `molecule-class`. Ha un solo attributo `id` numerico (`"1"`, `"2"`…: uno per catena). La lettera di catena **non viene scritta da nessuna parte**.
- **V3** — dentro `molecule`: `sequence` → `numbering-system` (`id`, `used-in-file="false"`) → `numbering-range` (`start`, `end`); poi `numbering-table` (`length`, `comment="sequence number in pdb file"`) con l'elenco dei numeri di residuo del PDB in ordine di posizione; poi `seq-data` con le lettere della sequenza. **Qui c'è già uno slot nativo per `authSeqId`.**
- **V4** — `seq-annotation` → `modification` → (`base-id`/`position`, `modified-type` = nome grezzo del residuo) e `segment` (`seg-name`, `base-id-5p`, `base-id-3p`). **Slot nativo per `residueName` non standard.**
- **V5** — `structure` → `model id="?"` → `model-info` (`method`, `resolution`), `base` (`position`, `base-type`, `atom`…), `str-annotation`. `model` ha quindi un attributo `id`; RNAView vi scrive il valore `?`.
- **V6** — `base-pair comment="?"` con figli, in quest'ordine: `base-id-5p` → `base-id` → `position`; `base-id-3p` → idem; `edge-5p`; `edge-3p`; `bond-orientation`. I caratteri sono copiati dalle colonne dell'output di RNAView: `edge-5p`/`edge-3p` valgono `W`/`H`/`S` ma anche `+`, `-`, `!`; **`bond-orientation` vale `c` o `t`** (un carattere), non `cis`/`trans`.
- **V7** — le coppie **intra-molecola** stanno in `molecule/structure/model/str-annotation`. Le coppie **fra molecole diverse** stanno in `rnaml/interactions/str-annotation`, e il loro `base-id` contiene anche `<molecule-id ref="N"/>`. Cioè RNAML codifica **strutturalmente** l'intra/inter-catena.
- **V8** — attributo `comment` visto su `base-pair`, `seq-annotation`, `numbering-table`, `secondary-structure-display`. `helix` (`id`, `base-id-5p`, `base-id-3p`, `length`), `single-strand` e `segment` esistono.
- **V9** — il writer **non emette mai** `base-triple`, `base-stack`, `analysis`, `program`, `database-entry`, `identity`, `taxonomy`, `molecule-class`, `reference`, `revision`, `pseudoknot` (0 occorrenze nel file), né alcun elemento per l'orientamento del filamento locale: su di essi non c'è alcuna evidenza oltre ai nomi della Figura 1.

### 1.4 Cosa resta non verificato

Elenco puntuale (12 voci) in [`open-questions.md`, R1](../open-questions.md#r1--dtd-esatto). Le più pesanti: obbligatorietà e ordine dei figli; attributi `#REQUIRED` (RNAView scrive `?` dove non sa: `model id="?"`, `comment="?"`, il che *suggerisce* che siano obbligatori); disponibilità di `comment` su `molecule`/`base-stack`/`base-triple`/`analysis`/`database-entry`; contenuto interno di `analysis`, `database-entry`, `base-stack`, `base-triple`; vocabolario di `bond-orientation`; semantica esatta di `5p`/`3p`.

---

## 2. Sintesi delle decisioni di mapping

| # | Decisione | Motivo in una riga |
|---|---|---|
| M1 | Un documento = un'analisi di un tool su una struttura; **una `molecule` per `authAsymId`** | RNAML è centrato sulla molecola/catena (V2, V7) |
| M2 | Un valore non riportato **non si scrive** (nessun elemento, nessuna chiave); niente segnaposto | XML non ha `null`; convenzione **diversa da quella JSON, di proposito** (§3) |
| M3 | I campi senza slot nativo viaggiano in un attributo `comment` con sintassi strutturata `RNA2DUnifier:{json}` | un DTD non ammette elementi/attributi estranei; nessun campo viene scartato (§6, §7) |
| M4 | **Molecola a lunghezza piena, posizioni = ordinali del modello** (le stesse del JSON e del BPSEQ); posizioni non note marcate `N` in `seq-data` e `?` in `numbering-table` | l'unica costruzione uguale per tutti i tool e coerente col JSON; costo dichiarato in §4 |
| M5 | `base-id-5p`/`base-id-3p` = residuo con posizione minore/maggiore; le edge seguono il proprio residuo | i nomi `5p`/`3p` affermano una polarità che il modello non garantisce (§5.3) |
| M6 | `normalizedFamily` **non viene scritta**: si ricostruisce da `edge-5p` + `edge-3p` + `bond-orientation` | verificato: 0 eccezioni su 4.103 coppie reali (§5.3) |
| M7 | `interChain` non è un valore: è la **collocazione** (molecola vs `interactions`) | è ciò che RNAML fa già (V7) |
| M8 | La provenienza sta **a livello di documento** in `analysis` | un documento = un tool; è la variante "compatta" di Q3 del JSON |

---

## 3. Assenza di valore: perché in RNAML non c'è `null`

Nel JSON (Task 14, §3) le chiavi sono sempre presenti e un valore assente è `null`. In RNAML si fa **l'opposto, e non per incoerenza**:

1. XML/DTD non ha `null`: `xsi:nil` è di XML Schema, non del DTD. Un elemento vuoto significherebbe "presente e vuoto", non "non riportato", e potrebbe violare un modello di contenuto `(#PCDATA)` o `EMPTY`.
2. In XML l'idioma per un dato opzionale assente è **non scrivere l'elemento**; è ciò che un lettore RNAML si aspetta.
3. La policy "nessun dato inventato" è rispettata allo stesso modo: **assente = il tool non lo riporta**. Nessun segnaposto (`?`, `!`, `n/a`, `--`, `0`) viene mai scritto per rappresentare un valore mancante — a differenza di RNAView, che scrive `?` e `!`.
4. Non si perde informazione: le chiavi possibili sono fissate da questo documento e dallo schema JSON, quindi "chiave assente" nel `comment` equivale univocamente a `null` (verificato: i fac-simile si riconvertono in JSON identico, §9).

**Rischio dichiarato.** Se il DTD dichiara alcuni elementi/attributi `#REQUIRED` (indizio: `model id="?"`, `comment="?"`), "omettere" non sarà lecito e servirà un valore: punto R5.

**Le due uniche eccezioni ai segnaposto** sono imposte dal formato, non scelte, e sono descritte nel §4: `N` in `seq-data` e `?` in `numbering-table` per le posizioni della molecola che il modello non conosce.

---

## 4. Costruzione della molecola (M4) — il punto strutturale

**Il problema.** RNAML è centrato sulla molecola: una `sequence` completa con la sua numerazione. Il nostro modello è centrato sulle interazioni: ha una tabella di residui **sparsa** (solo i residui che compaiono in almeno un'interazione) e, per 4 tool su 7, anche la sequenza completa.

**La regola proposta.** Per ogni `authAsymId` distinto (una sola molecola senza catena se è `null`, come per Barnaba e RNApolis):

1. **Lunghezza** `L` = lunghezza di `structure.sequence` se il tool la riporta, altrimenti la massima `position` della molecola. È la stessa regola che il `BpseqExporter` usa per la sua sequenza.
2. **Posizioni**: la posizione RNAML è la `position` del modello, **senza rinumerare**. Le coppie del fac-simile hanno così gli stessi numeri del JSON e del BPSEQ. `numbering-range` va da 1 a `L`.
3. **`numbering-table`** ([W], V3): `authSeqId` per ogni posizione presente nella tabella dei residui, `?` per le altre.
4. **`seq-data`** ([W], V3): la `structure.sequence` del tool se c'è; altrimenti, per ogni posizione, la lettera di `residueName` se è `A`/`C`/`G`/`U`, `N` in tutti gli altri casi (residuo non standard o posizione non nota). In quest'ultimo caso la molecola porta `"sequenceReported":false` nel `comment` (§7), così un lettore sa che `N` significa "non noto" e non "nucleotide riportato dal tool".
5. **`modification`** ([W], V4): per ogni residuo con `residueName` diverso da `A`/`C`/`G`/`U` (confronto esatto, maiuscole incluse), un elemento `modification` con `base-id/position` e `modified-type` = `residueName` **verbatim**.

**Verificato sui 54 file reali.** La lettera di `seq-data` coincide con `residueName` per tutti i residui standard (0 conflitti); i 7 residui non standard dei campioni (bpnet `A23`, FR3D `A23`, RNAView `a`, x3dna `GTP`) hanno tutti lettera `N` nella sequenza del tool dove questa esiste (3 su 3 per bpnet), coerentemente con la regola. Esempio reale (RNAView, 4PLX_A, posizione 76, `residueName` = `a`):
```xml
<seq-annotation>
  <modification>
    <base-id><position>76</position></base-id>
    <modified-type>a</modified-type>
  </modification>
</seq-annotation>
```

**Il costo, misurato.** Le posizioni che nessuna interazione tocca ricevono `N`/`?`. Nei documenti completi sono poche (mc-annotate 1YMO_A: 3 su 47; x3dna: 0 su tutti i campioni), ma con file molto sparsi diventano molte: il file Barnaba di solo stacking di `3J6B` referenzia 866 residui su 2.712, quindi 1.846 `?` nella `numbering-table`. Nei due fac-simile il rumore è amplificato perché sono **sottoinsiemi** del documento.

**Alternativa "S" (molecola sparsa)**: solo i residui della tabella, `position` = rango 1..k, niente marcatori. Costo: la `position` non è più quella del JSON/BPSEQ (servirebbe una lista di corrispondenza nel `comment`) e la sequenza completa del tool (quando c'è) non troverebbe posto in `seq-data` — sarebbe un campo relegato al `comment`. Scelta M4 perché non richiede né rinumerazioni né di spostare `sequence`; la decisione è del relatore: punto R2.

**Dipendenza da Q1 del JSON.** Per FR3D, Barnaba e RNApolis `authSeqId` è oggi il fallback posizione+1, e finirebbe nella `numbering-table` come numero di residuo PDB. Con RNAML il difetto è più visibile perché lo slot è nativo e si chiama "sequence number in pdb file" (V3). Da risolvere prima dell'exporter (open-questions Q1).

**Limite dichiarato: multi-catena.** Nessuno dei 54 campioni è multi-catena. La regola sopra vale per una catena; per più catene serve definire come si numerano le posizioni per molecola (RNAML riparte da 1 per molecola, V3): punto R8.

---

## 5. Mapping campo per campo

Le righe seguono l'inventario del Task 14 §2, senza aggiungerne né toglierne. **Ogni campo ha una collocazione.** Il tag indica quanto è solido lo slot (§1.2).

### 5.1 Livello struttura e residuo

| Campo del modello | Posizione in RNAML | Stato | Note e compromessi |
|---|---|---|---|
| `ExtendedRNASecondaryStructure.sequence` | `molecule/sequence/seq-data` | [W] | vedi §4, punto 4. `""` nel modello (F, V, X) → `seq-data` ricostruita con `N` e `sequenceReported:false` |
| `pairs` | `str-annotation/base-pair`, `base-stack` | [W]/[F] | vedi 5.3, 5.4 |
| `canonical` | — (derivabile: coppie `cWW`) | — | non scritta; nessun dato perso, si ricostruisce da edge + orientamento |
| `headerInfo` (`Map`) | `analysis` → `comment` chiave `header` | [X] | copia verbatim. Le chiavi già promosse (`PDB ID`, `Tool Version`) sono duplicate di proposito, come nel JSON (Q4) |
| `ResidueId.pdbId` | `database-entry` (`database`=`PDB`, `id`=valore) | [F]+[H] | `database-entry` è nella Figura 1; il contenuto è ipotesi. Valore verbatim: FR3D dà `"1YMO_A"`, che **non** è un PDB ID (R9) |
| `ResidueId.modelId` | attributo `model/@id` | [W] | sempre `1` (default autorizzato). Una `model` per valore distinto |
| `ResidueId.authAsymId` | una `molecule` per valore + `comment` chiave `authAsymId` | [W]+[X] | la molecola è nativa (V2), la lettera di catena no: RNAView non la scrive. Alternativa: `identity/name` (R3) |
| `ResidueId.authSeqId` | `molecule/sequence/numbering-table` | [W] | slot nativo (V3). `?` per posizioni non note. Fallback F/P/B: Q1 |
| `ResidueId.insertionCode` | `molecule` → `comment` chiave `insertionCodes` (mappa posizione→codice) | [X] | nessuno slot noto; omessa se tutti nulli. bpnet la valorizza sempre con `"?"` (Q2) |
| `ResidueId.residueName` | lettera in `seq-data`; se non standard anche `modification/modified-type` | [W] | vedi §4 |
| posizione interna (`Pair.pos + 1`, JSON `position`) | `base-id/position` | [W] | uguale al JSON/BPSEQ (M4) |

### 5.2 Provenienza (`AnalysisProvenance`)

| Campo | Posizione in RNAML | Stato | Note e compromessi |
|---|---|---|---|
| `toolName` | `analysis/program/prog-name` | [F]+[H] | `analysis` è nella Figura 1 e il brief lo indica per "metodi/programmi/versioni"; `program`/`prog-name` sono nomi ipotizzati dal redattore |
| `toolVersion` | `analysis/program/prog-version` | [F]+[H] | solo x3dna (variante *pair-only*); assente altrimenti |
| `executionDate` | `analysis` → `comment` chiave `executionDate` | [X] | si evita `prog-date` perché potrebbe significare la data di rilascio del programma, non l'esecuzione (R7) |
| `annotationType` | non scritto: è il tipo di elemento (`base-pair`/`base-stack`/`base-triple`) | [S] | ridondante nel JSON, qui è implicito |
| provenienza per-interazione | un solo `analysis` per documento | [F] | **precondizione**: tutte le interazioni hanno la stessa provenienza; l'exporter deve fallire altrimenti (M8, R7) |
| versione del mapping (nuovo, non è un campo del modello) | `analysis` → `comment` chiave `mappingVersion` | [X] | equivalente di `schemaVersion` del JSON |

### 5.3 Coppie di basi (`BasePairInteraction`)

| Campo | Posizione in RNAML | Stato | Note e compromessi |
|---|---|---|---|
| `firstResidue`, `secondResidue` | `base-id-5p` / `base-id-3p` → `base-id` → `position` | [W] | **riordinate per posizione** (M5): 5p = posizione minore. Si perde *quale dei due era "primo"* nel modello. Succede su 6 coppie su 176 di bpnet (nessuna negli altri 6 tool); non ha semantica nel modello oltre all'associazione con le edge, che segue il residuo (R6) |
| `firstEdge`, `secondEdge` | `edge-5p`, `edge-3p` (`W`/`H`/`S`) | [W] | edge **grezze non riordinate** (WP4 #10), seguono il proprio residuo. `null` → elemento assente |
| `cisTransOrientation` | `bond-orientation` | [W]+[H] | l'elemento è visto; il **vocabolario è il punto incerto**: RNAView scrive `c`/`t`, il brief dà `cis`/`trans`. I fac-simile usano `cis`/`trans` (come JSON e modello) con l'avvertenza in linea (R4). `null` → assente |
| `normalizedFamily` | **non scritta**; si ricostruisce | [S] | famiglia = prefisso `c`/`t` di `bond-orientation` + le due edge in ordine canonico W<H<S; se mancano edge o orientamento → `unknown`. **Verificato su 4.103 coppie reali: 3.746 ricostruibili esattamente, 357 senza edge/orientamento e tutte `unknown`, 0 eccezioni.** È una proprietà osservata, non garantita dal modello: se un giorno una coppia la violasse, l'exporter deve scrivere `normalizedFamily` nel `comment` invece di perderla |
| `strandOrientation` | `comment` chiave `strandOrientation` | [X] — **probabile slot nativo** | il testo del paper dice che `base-pair` descrive "the orientation of the glycosidic bond **and local strand**": è quasi certamente lo stesso concetto (parallelo/antiparallelo). Il nome dell'elemento non è noto → R4 |
| `saengerClassification` | `comment` chiave `saengerClassification` | [X] | nessuno slot noto. Verbatim nel formato del tool (`"XIX"`, `"19-XIX"`, `"!(b_s)"`). Il testo del paper cita anche "overall base pair geometry": potrebbe essere lo slot, non verificato (R4) |
| `originalLabel` | `comment` chiave `originalLabel` | [X] | nessuno slot noto. x3dna: `"WC"`, `"Wobble"`…; `"--"` verbatim (Q2) |
| `interChain` | **collocazione** dell'elemento | [S] | `false` → dentro `molecule/structure/model/str-annotation`; `true` → in `rnaml/interactions/str-annotation` con `<molecule-id ref="N"/>` nei `base-id` (V7). `null` (catena ignota: Barnaba, RNApolis) → come `false`, ma la molecola non porta `authAsymId` e da ciò si risale a "ignoto". Perde la distinzione `null`/`false` *per la singola coppia*; la conserva a livello di molecola |

### 5.4 Stacking (`StackingInteraction`)

| Campo | Posizione in RNAML | Stato | Note e compromessi |
|---|---|---|---|
| `firstResidue`, `secondResidue` | due `base-id` dentro `base-stack` | [F]+[H] | `base-stack` è nella Figura 1; i figli sono ipotesi. **Non riordinati** (nessuna polarità 5'/3' affermata) |
| `topology` | `comment` chiave `topology` | [X] | **nessuno slot nativo**: concetto RNAPDBee posteriore al DTD del 2002 (`upward`/`downward`/`outward`/`inward`) |
| `interChain` | collocazione, come 5.3 | [S] | |

### 5.5 Triple di basi (`BaseTripleInteraction`)

| Campo | Posizione in RNAML | Stato | Note e compromessi |
|---|---|---|---|
| `residues` (3) | tre `base-id` dentro `base-triple` | [F]+[H] | `base-triple` è nella Figura 1; i figli sono ipotesi. Ordine crescente per posizione |
| `confirmedByTool`, `derivedFromPairs` | `comment` chiavi omonime | [X] | **compromesso serio**: le triple oggi sono *sempre derivate* (`false`/`true`). Un lettore che ignora i `comment` le vedrebbe come triple riportate dal tool. Alternativa in R3 |
| collocazione | intra-molecola se i tre residui stanno nella stessa molecola, altrimenti `interactions` | [S] | regola dello stesso tipo di 5.3; nessun campione inter-catena |

### 5.6 Contenitore e tipi ausiliari

| Campo | Posizione in RNAML | Stato |
|---|---|---|
| `EnrichedRNASecondaryStructure.source` | non è un campo: sono `sequence` e `headerInfo` di 5.1 | — |
| `basePairInteractions`, `stackingInteractions`, `baseTripleInteractions` | i tre tipi di elemento dentro `str-annotation` | [W]/[F] |
| `BondType` (14 valori) | 12 famiglie → `edge-*` + `bond-orientation`; `UNKNOWN` → `base-pair` senza edge né orientamento; `STACKING` → `base-stack` | [W]/[S]/[F] |

### 5.7 Elementi RNAML volutamente non popolati

Non sono dimenticanze ma scelte già prese: `helix`, `pseudoknot`, `single-strand`, `segment` (eliche numerate, ordine di pseudoknot, loop: **esclusi dal relatore**, WP4), `distance-constraints`, `surface-constraints`, `model-info` (metodo/risoluzione: territorio mmCIF/WP3), `identity/taxonomy` (organismo: idem), `base`/`atom`/coordinate (non abbiamo coordinate), `secondary-structure-display`, `reference`, `revision`, `molecule-class`.

---

## 6. Campi che hanno richiesto una soluzione di estensione

Richiesta del Task 15 (punto 4). Nessun campo è stato scartato: quelli senza slot nativo noto viaggiano nel `comment` strutturato; quelli con slot probabile ma non verificato hanno la soluzione di ripiego indicata.

| Campo | Soluzione | Perché | Compromesso |
|---|---|---|---|
| `stackingTopology` | `comment` di `base-stack` | concetto RNAPDBee, non previsto dal DTD 2002 | un lettore RNAML standard non lo vede |
| `saengerClassification` | `comment` di `base-pair` | slot non noto ("overall base pair geometry" forse) | idem |
| `originalLabel` | `comment` di `base-pair` | nessuno slot noto | idem |
| `strandOrientation` | `comment` di `base-pair` | slot **probabile** ("local strand" nel paper), nome ignoto | se lo slot esiste, va usato e il `comment` tolto |
| `confirmedByTool`, `derivedFromPairs` | `comment` di `base-triple` | nessuno slot noto | **rischio semantico**: triple derivate lette come tool-riportate |
| `authAsymId` (lettera di catena) | `comment` di `molecule` | RNAView non la scrive; slot `identity/name` incerto | dipende da `comment` su `molecule` (non verificato) |
| `insertionCode` | `comment` di `molecule` (mappa) | nessuno slot noto | rara (solo bpnet, sempre `"?"`) |
| `executionDate` | `comment` di `analysis` | `prog-date` di semantica dubbia | dipende da `comment` su `analysis` (non verificato) |
| `headerInfo` (chiavi non promosse: `strand_name`, `File name`, `Chain ID`) | `comment` di `analysis` | nessuno slot | duplica le chiavi promosse |
| `mappingVersion`, `sequenceReported` | `comment` di `analysis` / `molecule` | non sono campi del modello: servono a rendere il documento leggibile senza ambiguità | — |
| `pdbId`, `toolName`, `toolVersion` | elementi ipotizzati (`database-entry`, `program`) | slot probabili nella Figura 1, contenuto ignoto | nomi interni da confermare (R1) |
| `interChain` | collocazione | nativo per struttura (V7) | distingue `null`/`false` solo a livello molecola |
| `normalizedFamily` | ricostruzione da edge + orientamento | nessuno slot per la famiglia già nominata | proprietà osservata su 4.103 coppie, non garantita (fallback nel `comment`) |
| `firstResidue`/`secondResidue` (ordine) | riordino per posizione | i nomi `5p`/`3p` impongono una polarità | si perde l'ordine originale su 6/176 coppie bpnet |

---

## 7. Sintassi del commento strutturato (M3)

- Un attributo `comment` il cui valore **inizia con `RNA2DUnifier:`** contiene, subito dopo, **un oggetto JSON compatto**: `comment='RNA2DUnifier:{"saengerClassification":"XIX"}'`. Ogni altro `comment` è una nota umana e va ignorato dai lettori automatici.
- Le chiavi sono **gli stessi nomi dello schema JSON** (`saengerClassification`, `strandOrientation`, `originalLabel`, `topology`, `confirmedByTool`, `derivedFromPairs`, `authAsymId`, `insertionCodes`, `executionDate`, `header`) più `mappingVersion` e `sequenceReported`. Un valore `null` **non si scrive** (M2).
- Ordine delle chiavi: quello della tabella 5.x. Codifica: UTF-8; l'attributo si scrive tra apici singoli così le virgolette del JSON non richiedono escape; un `'` nei valori si scrive `&apos;`.
- **Perché JSON dentro un attributo**: i valori reali contengono `;`, `=`, spazi, parentesi e trattini (`!(b_s)`, `19-XIX`, `~rHoogsteen`, `--`). Un formato `chiave=valore` richiederebbe una sintassi di escape propria; JSON ne ha già una, standard e con parser disponibili in ogni linguaggio.
- **Perché non elementi o attributi nuovi**: un documento con `<!DOCTYPE rnaml SYSTEM "rnaml.dtd">` non è valido se contiene nomi non dichiarati nel DTD, e i namespace non sono nel modello DTD.
- **Limite**: un lettore RNAML che ignora i `comment` conserva ogni dato nativo e perde solo le estensioni. È il compromesso di fondo di questa proposta (R3).

---

## 8. I fac-simile

Stessi dati degli esempi JSON, così i due formati si confrontano a fianco a fianco. Sono **sottoinsiemi** di 1YMO_A, come nel JSON.

| Fac-simile | Righe | Cosa mostra |
|---|---|---|
| [`1YMO_A.mcannotate.subset.example.rnaml.xml`](examples/1YMO_A.mcannotate.subset.example.rnaml.xml) | 121 | sequenza riportata dal tool; 6 coppie (una `unknown` senza figli, una con edge `S`/`W` in ordine non canonico), 3 stacking con topologia, 2 triple derivate; nessun `database-entry` (mc-annotate non riporta il PDB ID) |
| [`1YMO_A.x3dna.subset.example.rnaml.xml`](examples/1YMO_A.x3dna.subset.example.rnaml.xml) | 93 | sequenza non riportata (`N` + `sequenceReported:false`); `position` ≠ `authSeqId` (posizione 21 = residuo 25); `originalLabel` e Saenger nel formato x3dna; `database-entry` con `1YMO`; nessuno stacking |

Come leggerli accanto al JSON — la stessa coppia **(6,36)** dell'esempio mc-annotate:

| JSON | RNAML |
|---|---|
| `firstResidue: 6`, `secondResidue: 36` | `base-id-5p/…/position` = `6`, `base-id-3p/…/position` = `36` |
| `firstEdge: "S"`, `secondEdge: "W"` | `edge-5p` = `S`, `edge-3p` = `W` |
| `cisTransOrientation: "trans"` | `bond-orientation` = `trans` |
| `normalizedFamily: "tWS"` | *(non scritta: da `trans` + `S`,`W` → `tWS`)* |
| `strandOrientation: "parallel"`, `saengerClassification: "X"`, `originalLabel: null` | `comment='RNA2DUnifier:{"strandOrientation":"parallel","saengerClassification":"X"}'` |
| `interChain: false`, `provenance{…}` | dentro `molecule/…/str-annotation`; `analysis` di documento |

---

## 9. Verifiche eseguite

Fuori dal repository (script temporanei non versionati); tutte le cifre vengono dai 54 file campione con i parser e l'enricher reali.

| Verifica | Esito |
|---|---|
| Fac-simile ben formati (parser XML) | 2/2 (un errore vero trovato e corretto: un commento XML conteneva due trattini consecutivi) |
| **Round-trip**: un lettore indipendente XML→JSON ricostruisce da ciascun fac-simile un documento nella forma dello schema JSON; confronto con l'[esempio JSON](../json-export/examples/) corrispondente | **identici** per entrambi; il JSON ricostruito **valida** contro `rna2dunifier-structure.schema.json` |
| `normalizedFamily` ricostruibile da edge + orientamento | 3.746 coppie esatte, 357 senza edge/orientamento tutte `unknown`, **0 eccezioni** |
| Regola `residueName` ↔ `seq-data`/`modification` | 0 conflitti; 7 residui non standard (`A23` ×2 bpnet/FR3D, `a` RNAView, `GTP` x3dna) |
| Ordine `firstResidue > secondResidue` | 6 coppie su 176 in bpnet; 0 negli altri 6 tool e in tutti gli stacking |
| Posizioni non toccate da interazioni (richiedono `N`/`?`) | 0 x3dna; 3 FR3D; 27 mc-annotate; 61 RNAView; 62 RNApolis; 78 bpnet; 2.600 Barnaba (2.247 nei due file di `3J6B`) |

**Non verificato**: la validità contro il DTD (non disponibile). I fac-simile usano il `DOCTYPE` come RNAView ma **nessun validatore li ha confrontati con `rnaml.dtd`**. Nessun campione multi-catena, quindi la collocazione `interactions` e il caso `interChain = true` non sono coperti da dati reali.

---

## 10. Punti aperti

Raccolti, con decisione richiesta e default, in [`../open-questions.md`](../open-questions.md): **R1** DTD esatto (il più importante), **R2** molecola piena vs sparsa, **R3** meccanismo di estensione, **R4** vocabolario e slot nativi probabili, **R5** attributi obbligatori, **R6** ordine 5p/3p, **R7** provenienza a livello documento, **R8** multi-catena, **R9** `pdbId` di FR3D. Più i punti **Q1-Q5** già emersi nel design JSON, tra cui il difetto di `authSeqId`.
