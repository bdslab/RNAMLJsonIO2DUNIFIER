# Mapping RNAML per RNA2DUnifier — specifica di design

| | |
|---|---|
| **Stato** | **Implementato** — `RnamlExporter`, sul DTD reale (§1) e sulle decisioni di mapping (§2) |
| **Versione mapping** | `0.3.0` |
| **Data** | 2026-11-30 |
| **Inventario dei campi** | quello di [`json-schema-spec.md`, §2](../json-export/json-schema-spec.md#2-inventario-completo-dei-campi-del-modello), riusato senza modifiche |
| **File collegati** | [`RnamlExporter.java`](../../../src/main/java/it/unicam/cs/bdslab/rna2dunifier/exporter/RnamlExporter.java), fac-simile [mc-annotate](examples/1YMO_A.mcannotate.example.rnaml.xml) e [x3dna-DSSR](examples/1YMO_A.x3dna.example.rnaml.xml) (stessi dati degli [esempi JSON](../json-export/examples/)), DTD: [`rnaml.dtd`](rnaml.dtd), test: [`RnamlExporterTest`](../../../src/test/java/it/unicam/cs/bdslab/rna2dunifier/exporter/RnamlExporterTest.java), [`RnamlExporterWellFormednessTest`](../../../src/test/java/it/unicam/cs/bdslab/rna2dunifier/exporter/RnamlExporterWellFormednessTest.java); punti aperti in [`../open-questions.md`](../open-questions.md) |

Formato di riferimento: RNAML (Waugh et al. 2002, *RNA* 8:707-717). Se questo documento e i fac-simile divergono, prevale questo documento.

La versione 0.2.0 ha sostituito integralmente la prima bozza (0.1.0): da allora è stato trovato il PDF col **DTD reale**, trascritto per intero in [`rnaml.dtd`](rnaml.dtd) (§10). Non ci sono più ipotesi non verificate sui nomi degli elementi o sul loro annidamento. La versione 0.3.0 cambia solo la costruzione della numerazione della molecola (§4): un solo `numbering-system` con una `numbering-table` di soli interi 1…N, e nessuna deroga al *tipo* dichiarato dal DTD. I documenti prodotti sono validati contro il DTD da un test (§1.3, §8).

---

## 0. Cosa cambia rispetto alla versione 0.1.0

| Punto 0.1.0 | Ora (0.2.0) |
|---|---|
| DTD non reperibile; ogni elemento marcato `[W]`/`[F]`/`[H]` | **DTD reale, trascritto per intero** (§10). Tutti i nomi, l'annidamento e la cardinalità sono noti; restano ipotesi solo le scelte di *mapping* non dettate dal DTD (es. §5.4, M5) |
| `version="1.0"` | **`version="1.1"`**: l'unico valore ammesso dall'enumerazione `(1.1)` del DTD |
| Una `molecule` per `authAsymId` (M1) | **Una sola `molecule` per documento**: coerente con la promozione di `authAsymId`/`modelId`/`provenance` a `structure` nel JSON — un documento è già "un tool su una struttura", non su una catena |
| `strandOrientation`/Saenger/topologia/`originalLabel`/catena/`insertionCode` nel `comment` strutturato (`RNA2DUnifier:{json}`) | **Meccanismo di estensione respinto**: nell'RNAML generato si scrive solo ciò che può stare nell'RNAML, per retrocompatibilità. `strandOrientation` risulta uno **slot nativo confermato** (`<strand-orientation>`) e viene scritto come elemento reale; Saenger, topologia, lettera di catena e `insertionCode` **non hanno alcuno slot nativo** nel DTD reale e quindi **non vengono scritti da nessuna parte**: restano solo nel JSON (§6). `originalLabel` era nella stessa situazione a questa data; è stato rimosso dal modello e non esiste più nemmeno lì (§6) |
| `base-triple` con tre `base-id` | **Le triple sono escluse dall'export RNAML** (scelta di progetto): nessun `base-triple` viene mai scritto. Il DTD reale, comunque, le avrebbe modellate diversamente da come ipotizzato (raggruppamento di `base-pair`, non tre `base-id` diretti) — irrilevante ora che non si scrivono |
| `database-entry` ipotizzato `(database, id)` | **`(database, entry, path?)`** per il DTD reale: il codice PDB va in `<entry>`, non in un attributo `id` (quello è l'identificatore XML dell'elemento, `#REQUIRED`) |
| `analysis`/`database-entry` senza attributo `id` | Entrambi richiedono un **attributo `id` (XML `ID`) obbligatorio**: assegnato (`an1`, `db1`) e collegato dalla `molecule` tramite `analysis-ids`/`database-ids` (M10) |
| `executionDate` nel `comment` di `analysis` | **Slot nativo confermato**: `analysis/date/(day,month,year)`, interi separati — non una stringa ISO-8601 libera. `executionDate` viene parsato |
| `bond-orientation` ipotizzato `cis`/`trans` | **`c`/`t`**, confermato: il DTD lo dichiara `CDATA` (stringa libera, non enumerazione), e il writer reale di RNAView usa proprio `c`/`t` |
| ID numerici (`id="1"`) | Tutti gli ID generati sono **Name XML validi** (`mol1`, `num1`, `num2` (solo nella 0.2.0, vedi §0.1), `model1`, `an1`, `db1`): un `ID` XML non può iniziare con una cifra |
| `interChain`/collocazione in `interactions` | **Non applicabile**: il concetto è stato rimosso dal modello Java a monte; con una sola `molecule` per documento non c'è comunque una seconda molecola verso cui essere "inter-catena" |

### 0.1 Cosa cambia dalla 0.2.0 alla 0.3.0

| Punto 0.2.0 | Ora (0.3.0) |
|---|---|
| Due `numbering-system`: `num1` con `numbering-range` 1…L, `num2` con la `numbering-table`, entrambi `used-in-file="false"` | **Un solo `numbering-system` `num1`, `used-in-file="true"`**, con **una `numbering-table length="N"` di soli interi `1 2 … N`** (alternativa 3). Nessun `numbering-range` |
| `?` nella `numbering-table` per le posizioni non note, con deroga al tipo «space delimited integers» | **Nessun `?` e nessuna deroga**: la tabella ha solo interi, come dichiara il DTD |
| Numero d'autore (`authSeqId`) nella `numbering-table` | **Non più scritto in RNAML**: resta solo nel JSON. La tabella porta la posizione di riferimento: con un riferimento mmCIF/PDB, la posizione nella sequenza completa (`_entity_poly_seq`, con i residui non modellati inclusi); senza riferimento, la posizione ordinale del modello, quella già usata da BPSEQ e JSON |
| Dipendenza da Q1 (`authSeqId` di FR3D, Barnaba e RNApolis = posizione+1, finiva nella tabella) | **Eliminata** per l'RNAML: il numero d'autore non è più nel file |
| — | La variante «`?` per le posizioni non modellate» **non è adottata**: è ancora da confermare. Se verrà adottata, si applica in un solo punto di `RnamlExporter` (`numberingTableTokens`) |

---

## 1. Il DTD reale

### 1.1 Provenienza

Trovato come PDF leggibile (non più necessario dedurlo da un writer reale o dalla sola Figura 1 del paper). Trascritto per intero in [`rnaml.dtd`](rnaml.dtd) (**§10**); questo documento vi fa riferimento direttamente, senza più la legenda di stati di verifica `[W]`/`[F]`/`[H]`/`[X]`/`[S]` della prima bozza (0.1.0) — non serve più: ogni affermazione su nomi, annidamento e cardinalità è ora verificabile leggendo quel file.

### 1.2 Cosa l'analisi precedente (writer reale di RNAView, 0.1.0) aveva già indovinato giusto

Utile solo come nota storica, non più come fonte di verità (quella è il DTD stesso, §10): l'analisi del writer di RNAView (`rnaxml-new.c`) aveva correttamente anticipato `base-id-5p`/`base-id-3p` → `base-id` → `position`, `edge-5p`/`edge-3p`, l'esistenza di `bond-orientation` **e il suo vocabolario `c`/`t`** (contro l'ipotesi `cis`/`trans` del brief iniziale), `numbering-system`/`numbering-table`/`seq-data`, `modification`/`modified-type`. Aveva sbagliato un solo punto strutturale, non di vocabolario: `numbering-table` non è un fratello di `numbering-system` sotto `sequence` (il writer di RNAView non lo mostrava neppure, essendo un'inferenza della versione 0.1.0 del documento) — il DTD reale lo vincola a stare **dentro** un `numbering-system` dedicato, dato che `numbering-system` ammette **o** `numbering-range*` **o** `numbering-table`, non un terzo contenitore a parte (§4, punto 3).

### 1.3 Validazione contro il DTD

La conformità al DTD è verificata da un test, `RnamlExporterWellFormednessTest`: un parser JAXP validante (`setValidating(true)`) legge i documenti prodotti da `RnamlExporter` e risolve il `rnaml.dtd` del loro DOCTYPE nel file locale [`rnaml.dtd`](rnaml.dtd), senza accessi alla rete. Ogni errore di validità (ordine e cardinalità dei figli, attributi obbligatori, collegamenti `ID`/`IDREF`, nomi non dichiarati) fa fallire il test. I casi coperti sono in §8.

Il DTD dichiara il contenuto delle foglie solo come testo: la validazione non controlla quindi il vocabolario dei valori (ad es. `c`/`t` di `bond-orientation`), verificato da `RnamlExporterTest`. La validazione sta solo nei test: `RnamlExporter` non valida ciò che scrive, e il DTD non è incluso nel jar.

---

## 2. Sintesi delle decisioni di mapping

| # | Decisione | Motivo in una riga |
|---|---|---|
| M1 | Un documento = un'analisi di un tool su una struttura; **una sola `molecule` per documento** (non più una per catena) | coerente con la promozione di `authAsymId` a `structure` nel JSON; semplifica, nessun campione reale è multi-catena |
| M2 | Un valore non riportato **non si scrive** (nessun elemento, nessun attributo); niente segnaposto | XML non ha `null`; convenzione **diversa da quella JSON**, di proposito (§3) |
| M3 | **Nessun meccanismo di estensione**: solo gli slot nativi del DTD reale vengono popolati | scelta di progetto (§0); i campi senza slot nativo restano solo nel JSON (§6) |
| M4 | **Molecola a lunghezza piena**, posizioni = posizione di riferimento 1…N (con un riferimento, la posizione in `_entity_poly_seq`; senza, l'ordinale del modello: le stesse del JSON e del BPSEQ); posizioni non note marcate `N` in `seq-data`; `numbering-table` con i soli interi 1…N, senza `?` | scelta confermata (alternativa 3 per la numerazione, 0.3.0); unica costruzione uguale per tutti i tool e coerente col JSON; costo dichiarato in §4 |
| M5 | `base-id-5p`/`base-id-3p` = residuo con posizione minore/maggiore; le edge seguono il proprio residuo | i nomi `5p`/`3p` affermano una polarità che il modello non garantisce; il DTD non impone quale sia 5p (§5.3) |
| M6 | `normalizedFamily` **non viene scritta**: si ricostruisce da `edge-5p` + `edge-3p` + `bond-orientation` | nessuno slot nativo per la famiglia Leontis-Westhof già nominata; verificato: 0 eccezioni su 4.097 coppie reali (§5.3) |
| M7 | `strandOrientation` **è** uno slot nativo (`<strand-orientation>`), scritta come elemento reale quando riportata | confermato dal DTD reale (non più un'ipotesi, §0) |
| M8 | La provenienza sta **a livello di documento**, in un solo `<analysis>` | un documento è un tool; è già così *nel modello* (`EnrichedRNASecondaryStructure.getProvenance()`), non più solo una convenzione dell'exporter |
| M9 | **Nessuna tripla di basi scritta** (`base-triple` mai emesso) | scelta di progetto (§0); le triple restano solo nel JSON, dove sono comunque sempre derivate |
| M10 | `molecule` è collegata ad `analysis`/`database-entry` tramite gli attributi `analysis-ids`/`database-ids` (IDREFS) | meccanismo di collegamento nativo del DTD, usato correttamente invece di lasciare le tre sezioni scollegate |

---

## 3. Assenza di valore: perché in RNAML non c'è `null`

Nel JSON le chiavi sono sempre presenti e un valore assente è `null`. In RNAML si fa **l'opposto, e non per incoerenza**:

1. XML/DTD non ha `null`: `xsi:nil` è di XML Schema, non del DTD. Un elemento vuoto significherebbe "presente e vuoto", non "non riportato".
2. In XML l'idioma per un dato opzionale assente è **non scrivere l'elemento**; è ciò che un lettore RNAML si aspetta, ed è ciò che il DTD reale rende possibile ovunque (quasi tutti gli elementi di `base-pair`/`base-stack`/`analysis` sono opzionali, `?` o `*`).
3. La policy "nessun dato inventato" è rispettata allo stesso modo: **assente = il tool non lo riporta**. Nessun segnaposto (`?`, `!`, `n/a`, `--`, `0`) viene mai scritto per rappresentare un valore mancante.

**L'unica eccezione ai segnaposto**, imposta dal formato e non scelta, è descritta nel §4: `N` in `seq-data`, per le posizioni della molecola che il modello non conosce. (La 0.2.0 ne aveva una seconda, `?` in `numbering-table`: dalla 0.3.0 non esiste più.)

---

## 4. Costruzione della molecola (M4)

**Il problema.** RNAML è centrato sulla molecola: una `sequence` completa con la sua numerazione. Il nostro modello è centrato sulle interazioni: ha una tabella di residui **sparsa** (`EnrichedRNASecondaryStructure.getResidueByPosition()`, solo i residui che compaiono in almeno un'interazione) e, per 4 tool su 7, anche la sequenza completa (`ExtendedRNASecondaryStructure.getSequence()`).

**La regola.**

1. **Lunghezza** `L` = lunghezza di `structure.sequence` se il tool la riporta, altrimenti la massima posizione referenziata da un'interazione (`residueByPosition.lastKey() + 1`). È la stessa regola che `BpseqExporter` usa per la sua sequenza.
2. **Posizioni**: la posizione RNAML è la `position` del modello (1-based, la stessa del JSON e del BPSEQ), **senza rinumerare**. Con un riferimento mmCIF/PDB (`RnaUnifier.processLocal` e i metodi collegati) quella posizione è già la posizione nella sequenza completa del riferimento (`_entity_poly_seq`, con i residui non modellati inclusi); senza riferimento è l'ordinale del modello.
3. **Un solo `<numbering-system>`** (alternativa 3; nella 0.2.0 erano due): `id="num1"`, con dentro una sola `numbering-table length="N"`. Il DTD vincola il contenuto di un `numbering-system` a **o** `numbering-range*` **o** `numbering-table`, mai entrambi: si usa la tabella e nessun `numbering-range`. Dichiara **`used-in-file="true"`**: i `base-id/position` del documento (in `seq-annotation` e in `structure`) usano esattamente questa numerazione.
4. **`numbering-table`**: i soli interi `1 2 … N`, separati da spazi e a capo ogni 10 token per leggibilità (sicuro perché la tokenizzazione per spazi bianchi non cambia il valore). **Nessun `?` e nessun numero d'autore**: il tipo dichiarato dal DTD («space delimited integers») è rispettato per intero, senza deroghe. Il numero d'autore (`authSeqId`) non si scrive in RNAML, resta solo nel JSON. **La variante con `?` per le posizioni non modellate non è adottata**: è ancora da confermare; se verrà adottata, andrà applicata in un solo punto, `RnamlExporter.numberingTableTokens`.
5. **`seq-data`**: la `structure.sequence` del tool se c'è, verbatim, **senza interruzioni di riga o spazi aggiunti** (a differenza di `numbering-table`, qui *ogni* carattere di `#PCDATA` è dato: uno spazio o un a-capo cosmetico corromperebbe la sequenza per un lettore che non sappia impliciamente di doverli rimuovere — un difetto reale della versione 0.1.0 del documento, corretto qui). Altrimenti, per ogni posizione, la lettera di `residueName` se è esattamente `A`/`C`/`G`/`U`, altrimenti **`N`** (residuo non standard o posizione non referenziata da alcuna interazione). **`N` non è un'invenzione**: il DTD elenca esplicitamente i codici IUPAC ammessi in `seq-data`, e `N` vi compare come "`G|A|U|C`" — cioè "base non specificata", esattamente la semantica che serve qui. (La versione 0.1.0 del documento portava comunque questo stesso caso con un flag `"sequenceReported":false` nel `comment`, ora impossibile per M3; non serve più: `N` da solo è già un valore IUPAC legittimo, non un segnaposto fuori vocabolario.)
6. **`modification`**: per ogni residuo con `residueName` diverso da `A`/`C`/`G`/`U` (confronto esatto, maiuscole incluse), un `<seq-annotation><modification>` con `base-id/position` e `modified-type` = `residueName` verbatim. Invariata rispetto alla 0.1.0.

**Verificato sui 54 file reali** (stesse cifre della versione 0.1.0 del documento, dato che derivano dagli stessi parser/enricher, non dal mapping XML): la lettera di `seq-data` coincide con `residueName` per tutti i residui standard (0 conflitti); i residui non standard dei campioni (bpnet `A23`, FR3D `A23`, RNAView `a`, x3dna `GTP`) ricevono tutti lettera `N` dove la sequenza del tool esiste, coerentemente con la regola.

**Il costo, misurato** (nella 0.2.0; dipende dai dati, non dal formato di export). Le posizioni che nessuna interazione tocca ricevono `N` in `seq-data` quando il tool non riporta la sequenza; nella 0.2.0 ricevevano anche `?` in `numbering-table`, ora no: la tabella è sempre 1…N, qualunque cosa referenzino le interazioni. Nei documenti completi sono poche (mc-annotate 1YMO_A: 3 su 47; x3dna: 0 su tutti i campioni).

**Dipendenza da Q1 del JSON** (eliminata dalla 0.3.0). Nella 0.2.0, per FR3D, Barnaba e RNApolis `authSeqId` era il fallback posizione+1 e finiva in `numbering-table`. Ora il numero d'autore non è più scritto in RNAML, quindi Q1 non incide più su questo formato (incide ancora sul JSON).

**Limite dichiarato: multi-catena.** Nessuno dei 54 campioni è multi-catena. Con una sola `molecule` per documento (M1), un documento multi-catena richiederebbe una revisione di questa intera sezione (più catene nella stessa molecola, o più molecole collegate da `<interactions>`): non implementato, perché non necessario oggi e perché il modello Java stesso promuove un solo `authAsymId` per documento.

---

## 5. Mapping campo per campo

Le righe seguono l'inventario di [`json-schema-spec.md`, §2](../json-export/json-schema-spec.md#2-inventario-completo-dei-campi-del-modello), senza aggiungerne né toglierne.

### 5.1 Livello struttura e residuo

| Campo del modello | Posizione in RNAML | Note |
|---|---|---|
| `ExtendedRNASecondaryStructure.sequence` | `molecule/sequence/seq-data` | vedi §4, punto 5 |
| `pairs` (non-stacking) | `molecule/structure/model/str-annotation/base-pair` | vedi 5.3 |
| `pairs` (stacking) | `molecule/structure/model/str-annotation/base-stack` | vedi 5.4 |
| `canonical` | — (derivabile: coppie `cWW`) | non scritta; si ricostruisce da edge + orientamento |
| `headerInfo` (`Map`) | **non scritta** | nessuno slot nativo per una mappa chiave-valore arbitraria; niente più `comment` (M3). Resta solo nel JSON (`structure.header`) |
| `ResidueId.pdbId` | `database-entry` (`<database>PDB</database>`, `<entry>{valore}</entry>`) | solo se non `null`; valore verbatim (FR3D dà `"1YMO_A"`, non un vero PDB ID — R9, ancora aperto) |
| `ResidueId.modelId` | attributo `model/@id` (valore fisso `"model1"`, un solo `model`) | `1` senza riferimento, il `modelNumber` del riferimento con uno; in RNAML è la presenza di un solo `<model>`, non un numero scritto in chiaro |
| `ResidueId.authAsymId` | **non scritta** | nessuno slot nativo per la lettera di catena (il writer reale di RNAView non la scrive neppure lui); niente più `comment` (M3). Resta solo nel JSON (`structure.authAsymId`) |
| `ResidueId.authSeqId` | **non scritto in RNAML** | solo JSON (`residues[].authSeqId`). La `numbering-table` (`molecule/sequence/numbering-system/numbering-table`) contiene invece la posizione 1…N (§4): dalla 0.3.0 non c'è più il numero d'autore e non c'è mai un `?` |
| `ResidueId.insertionCode` | **non scritta** | nessuno slot nativo appropriato (il `<base>/<insertion>` del DTD è per codici di inserzione in strutture 3D con coordinate, fuori scopo qui, §5.6); niente più `comment` (M3). Resta solo nel JSON. Lo riportano x3dna-DSSR, mc-annotate, FR3D (formato testuale) e Barnaba (con `# residue-map`); la colonna di bpnet vale sempre `"?"` e non viene salvata |
| `ResidueId.residueName` | lettera in `seq-data`; se non standard anche `seq-annotation/modification/modified-type` | vedi §4 |
| posizione interna (`Pair.pos + 1`, JSON `position`) | `base-id/position` | uguale al JSON/BPSEQ (M4); è anche il valore della `numbering-table` alla stessa posizione |

### 5.2 Provenienza (`EnrichedRNASecondaryStructure.getProvenance()`, unica per documento)

| Campo | Posizione in RNAML | Note |
|---|---|---|
| `toolName` | `analysis/program/prog-name` | verbatim, es. `MCANNOTATE` |
| `toolVersion` | `analysis/program/prog-version` | solo se non `null` (solo x3dna, variante *pair-only*) |
| `executionDate` | `analysis/date/(day,month,year)` | slot nativo confermato: tre interi, non una stringa ISO-8601. Parsato da `Instant` |
| provenienza unica per documento | un solo `<analysis>`, collegato a `molecule` via `analysis-ids="an1"` | garantita dal modello stesso (`EnrichedRNASecondaryStructure.getProvenance()` è un campo unico, non più una per interazione): non serve più una precondizione né un controllo a parte nell'exporter |

### 5.3 Coppie di basi (`BasePairInteraction`)

| Campo | Posizione in RNAML | Note |
|---|---|---|
| `firstResidue`, `secondResidue` | `base-id-5p`/`base-id-3p` → `base-id` → `position` | **riordinate per posizione** (M5): 5p = posizione minore, 3p = posizione maggiore. Si perde *quale dei due era "primo"* nel modello — non succede in nessuna delle 4.097 coppie dei 54 campioni; non ha semantica nel modello oltre all'associazione con le edge, che segue il residuo |
| `firstEdge`, `secondEdge` | `edge-5p`, `edge-3p` | edge grezze, **seguono il proprio residuo** attraverso il riordino di cui sopra. Omesse (non `<edge-5p>`/`<edge-3p>`) se `null` |
| `cisTransOrientation` | `bond-orientation` | **`c`/`t`** (confermato dal DTD reale, CDATA libero — non `cis`/`trans`). Scritto anche per una coppia di famiglia `unknown`, se il tool ne riporta l'orientamento. Omesso se `null` |
| `normalizedFamily` | **non scritta**; si ricostruisce da `edge-5p` + `edge-3p` + `bond-orientation` | nessuno slot nativo. Verificato su 4.097 coppie reali: 3.740 ricostruibili esattamente, 357 tutte `unknown` (25 con l'orientamento; 302 senza bordi, 42 con uno, 13 con due; mai orientamento e due bordi insieme), 0 eccezioni |
| `strandOrientation` | `strand-orientation` | **slot nativo confermato** (§0, M7): scritto verbatim quando riportato (solo mc-annotate), omesso altrimenti |
| `saengerClassification` | **non scritta** | nessuno slot nativo nel DTD reale (il testo del paper citava "overall base pair geometry", ma nessun elemento del DTD lo rappresenta); niente più `comment` (M3). Resta solo nel JSON |

`originalLabel` non compare più in questa tabella: rimosso dal modello Java, prima ancora di arrivare a questo exporter (non era mai stato scritto qui: nessuno slot nativo). Vedi [`json-schema-spec.md`](../json-export/json-schema-spec.md), D11.

`interChain` non compare in questa tabella: è stato rimosso dal modello Java, prima ancora di arrivare a questo exporter.

### 5.4 Stacking (`StackingInteraction`)

| Campo | Posizione in RNAML | Note |
|---|---|---|
| `firstResidue`, `secondResidue` | due `base-id` dentro `base-stack` | **non riordinati** (nessuna polarità 5'/3' nel DTD per `base-stack`: è semplicemente `(base-id, base-id)`) |
| `topology` | **non scritta** | nessuno slot nativo: concetto RNAPDBee posteriore al DTD del 2002; niente più `comment` (M3). Resta solo nel JSON (solo mc-annotate) |

### 5.5 Triple di basi (`BaseTripleInteraction`)

**Non esportate affatto** (M9, scelta di progetto): `RnamlExporter` non legge nemmeno `EnrichedRNASecondaryStructure.getBaseTripleInteractions()`. Restano solo nel JSON, dove sono comunque sempre derivate (nessun flag).

### 5.6 Elementi RNAML volutamente non popolati

Non sono dimenticanze ma scelte già prese (o conseguenza diretta delle decisioni sopra): `helix`, `pseudoknot`, `single-strand`, `segment` (eliche numerate, ordine di pseudoknot, loop: esclusi), `distance-constraint`, `surface-constraint`, `model-info` (metodo/risoluzione: territorio mmCIF), `identity`/`taxonomy` (organismo: idem), `base`/`atom`/`coordinates` (struttura 3D: non abbiamo coordinate), `base-conformation` (angoli torsionali: idem), `secondary-structure-display`, `reference`, `revision`, `molecule-class`, `interactions` (nessuna seconda molecola, M1), `base-triple` (M9).

---

## 6. Campi che restano solo nel JSON

Conseguenza diretta di M3 (nessun meccanismo di estensione): questi campi del modello **non hanno alcuna rappresentazione in RNAML**, in nessuna forma. Non sono persi dal progetto — restano nello schema JSON — ma un consumatore che legga solo il file RNAML non li vedrà mai.

| Campo | Perché non c'è slot nativo |
|---|---|
| `saengerClassification` | nessun elemento del DTD lo rappresenta (§5.3) |
| `topology` (stacking) | concetto RNAPDBee, posteriore al DTD 2002 (§5.4) |
| `authAsymId` (lettera di catena) | il DTD non ha un elemento/attributo per la lettera di catena distinto dall'`id` numerico/simbolico di `molecule`; confermato anche dal writer reale di RNAView, che non la scrive (§1.2) |
| `insertionCode` | lo slot apparentemente più vicino (`base/insertion`) appartiene alla sezione di struttura 3D con coordinate, fuori scopo qui (§5.6) |
| `headerInfo` (mappa verbatim) | nessuno slot per una mappa chiave-valore arbitraria |
| `confirmedByTool`, `derivedFromPairs`, e le triple stesse | **esclusione deliberata** (M9), non solo mancanza di slot |
| `authSeqId` | non è mancanza di slot: lo slot `numbering-table` esiste, ma la scelta (alternativa 3, 0.3.0) è scriverci la posizione 1…N e non il numero d'autore (§4) |

`originalLabel` non compare più in questa tabella: non è un campo "solo JSON", è stato **rimosso del tutto** dal modello — non esiste più nemmeno nel JSON.

---

## 7. I fac-simile

Stessi dati degli esempi JSON, così i due formati si confrontano a fianco a fianco — ora il **documento completo** di `1YMO_A`, non un sottoinsieme a mano.

| Fac-simile | Cosa mostra |
|---|---|
| [`1YMO_A.mcannotate.example.rnaml.xml`](examples/1YMO_A.mcannotate.example.rnaml.xml) | sequenza riportata dal tool (`seq-data` piena); coppie con `strand-orientation` nativo valorizzato; `base-stack` per ogni stacking di mc-annotate; nessun `database-entry` (mc-annotate non riporta il PDB ID) |
| [`1YMO_A.x3dna.example.rnaml.xml`](examples/1YMO_A.x3dna.example.rnaml.xml) | sequenza non riportata (`seq-data` ricostruita, con `N` dove non nota); `numbering-table` 1…N; `database-entry` con `1YMO`; nessuno stacking; nessuna `strand-orientation` (x3dna non la riporta) |

Entrambi generati con l'exporter vero (non a mano), con uno script temporaneo non versionato poi eliminato (stessa convenzione degli esempi JSON). Rigenerati con la 0.3.0 il 2026-11-30, con gli stessi input (mc-annotate `1YMO_A.txt`, x3dna `1YMO_A.json`): cambiano la sezione `sequence`, con un solo `numbering-system`, e la data di esecuzione. Quello di mc-annotate è stato rigenerato il 2026-12-30: si aggiungono tre `edge-3p`, in coppie senza orientamento di cui il tool riporta un bordo.

Come leggerli accanto al JSON — la stessa coppia (1,25) dell'esempio x3dna:

| JSON | RNAML |
|---|---|
| `firstResidue: 1`, `secondResidue: 25` | `base-id-5p/…/position` = `1`, `base-id-3p/…/position` = `25` |
| `firstEdge: "W"`, `secondEdge: "W"` | `edge-5p` = `W`, `edge-3p` = `W` |
| `cisTransOrientation: "cis"` | `bond-orientation` = `c` |
| `normalizedFamily: "cWW"` | *(non scritta: da `c` + `W`,`W` → `cWW`)* |
| `saengerClassification: "19-XIX"` | *(non scritta: nessuno slot nativo — §6)* |
| provenienza del documento | `<analysis>` unico, collegato a `molecule` via `analysis-ids` |

---

## 8. Verifiche eseguite

A differenza della versione 0.1.0 del documento (verificata con script temporanei fuori dal repository), queste sono ora test JUnit permanenti nel repository:

| Verifica | Dove | Esito |
|---|---|---|
| XML ben formato, radice `<rnaml version="1.1">`, DOCTYPE presente | `RnamlExporterTest#wellFormedWithCorrectRootAndDoctype` | passa |
| `saengerClassification`/`topology`/lettera di catena/`insertionCode` non compaiono mai nell'output (verificato con valori sentinella distintivi) | `RnamlExporterTest#fieldsWithoutNativeSlotNeverAppear` | passa |
| Nessun `base-triple` mai scritto | `RnamlExporterTest#noBaseTripleEverWritten` | passa |
| Ogni attributo `id` è un Name XML valido | `RnamlExporterTest#everyIdAttributeIsAValidXmlName` | passa |
| `base-pair`: riordino 5p/3p, edge che seguono il proprio residuo, `bond-orientation` c/t, `strand-orientation` solo se riportata | `RnamlExporterTest#basePairFieldsMapCorrectly` | passa |
| `base-stack`: due posizioni non riordinate | `RnamlExporterTest#baseStackFieldsMapCorrectly` | passa |
| `database-entry`/`analysis` a livello di documento, conversione `executionDate` → day/month/year | `RnamlExporterTest#databaseEntryAndAnalysis` | passa |
| `molecule` collegata via `analysis-ids`/`database-ids` | `RnamlExporterTest#moleculeLinksAnalysisAndDatabaseEntry` | passa |
| Nessun `pdbId` → nessun `database-entry`, nessun attributo `database-ids` | `RnamlExporterTest#noDatabaseEntryWhenPdbIdAbsent` | passa |
| Residuo non standard → `<modification>`; `seq-data` con fallback `N` | `RnamlExporterTest#modificationAndSeqDataFallback` | passa |
| Posizione non referenziata → ordinale in `numbering-table`, `N` in `seq-data` | `RnamlExporterTest#gapPositionGetsItsOrdinalAndN` | passa |
| `authSeqId` nullo → la tabella non cambia (1…N, senza `?`), mai la stringa «null» | `RnamlExporterTest#nullAuthSeqIdDoesNotAppearInNumberingTable` | passa |
| Un solo `numbering-system` (`num1`, `used-in-file="true"`), nessun `numbering-range` | `RnamlExporterTest#oneNumberingSystemAndNoRange` | passa |
| `numbering-table` = 1…N, con N = lunghezza di `seq-data`, per ciascuno dei sette tool, senza `?` | `RnamlExporterTest#numberingTableIsOneToNForEveryTool` | passa |
| Con un riferimento (4PLX catena B): tabella 1…76, `seq-data` di 76 lettere, nessun `base-id` nelle posizioni non modellate 56-58; senza riferimento: 1…73 | `RnamlExporterTest#numberingTableWithAndWithoutReference` | passa |
| Il documento resta ben formato e con DOCTYPE | `RnamlExporterTest#documentKeepsDoctypeAndIsWellFormed` | passa |
| XML ben formato per **ciascuno dei 54 file campione** (7 tool, tutte le varianti) | `RnamlExporterWellFormednessTest#everySampleExportsWellFormedXml` | **54/54 ben formati** |
| Validità contro il DTD, senza riferimento, per **ciascuno dei 54 file campione** | `RnamlExporterWellFormednessTest#everySampleIsValidAgainstTheDtd` | **54/54 validi** |
| Validità contro il DTD con un riferimento mmCIF, un campione per ciascuno dei sette tool (4PLX catena B; per RNAview 4V9D catena AV) | `RnamlExporterWellFormednessTest#documentsWithAReferenceAreValidAgainstTheDtd` | **7/7 validi** |
| Validità contro il DTD con un riferimento PDB (4PLX catena B) | `RnamlExporterWellFormednessTest#documentWithAPdbReferenceIsValidAgainstTheDtd` | passa |
| Validità contro il DTD con un riferimento e zero interazioni | `RnamlExporterWellFormednessTest#documentWithAReferenceAndNoInteractionsIsValidAgainstTheDtd` | passa |
| Validità contro il DTD dei due fac-simile in [`examples/`](examples/) | `RnamlExporterWellFormednessTest#examplesInDocsAreValidAgainstTheDtd` | **2/2 validi** |
| Controlli negativi (documenti sintetici, ottenuti alterando un documento valido): figli di `base-pair` in ordine errato, `molecule` senza `id`, `analysis-ids` verso un `id` inesistente, elemento non dichiarato | `RnamlExporterWellFormednessTest#alteredDocumentsAreRejected` | **4/4 rifiutati** |

**Non verificato**: nessun campione multi-catena.

Esecuzione dell'intera suite: `mvn test` → tutti i test passano.

---

## 9. Punti aperti

La maggior parte dei punti aperti della versione 0.1.0 del documento è stata chiusa (DTD reale trovato, decisioni di mapping raccolte). Stato aggiornato:

| Punto | Stato |
|---|---|
| **R1** — DTD esatto | **Chiuso**: trascritto per intero in [`rnaml.dtd`](rnaml.dtd) (§10) |
| **R2** — molecola piena vs sparsa | **Chiuso**: confermata piena (§4) |
| **R3** — meccanismo di estensione | **Chiuso**: respinto (M3); i campi senza slot restano solo nel JSON (§6) |
| **R4** — vocabolario `bond-orientation`; slot nativi probabili | **Chiuso**: `c`/`t` confermato dal DTD; `strand-orientation` confermato nativo (M7); Saenger confermato **senza** slot nativo |
| **R5** — attributi obbligatori nel DTD | **Chiuso**: il DTD reale dichiara esattamente quali (`rnaml/@version`, `molecule/@id`, `numbering-system/@id`, `numbering-table/@length`, `analysis/@id`, `database-entry/@id`, gli `@ref` di `molecule-id`/`base-pair-id`/`helix-id`); tutti popolati da `RnamlExporter` |
| **R6** — ordine 5p/3p | **Resta una scelta di mapping** (M5), non dettata dal DTD: il DTD non dice quale dei due residui di una coppia sia "5p". Implementata e testata, non più "aperta" in attesa di decisione |
| **R7** — provenienza per-documento; `executionDate` | **Chiuso**: la provenienza è già unica per documento nel modello; `executionDate` ha uno slot nativo confermato (`analysis/date`) |
| **R8** — multi-catena | **Non affrontato** (invariato): con una sola `molecule` per documento (M1), un caso multi-catena richiederebbe rivedere l'intera costruzione della molecola; nessun campione reale lo esercita |
| **R9** — `pdbId` di FR3D non è un vero PDB ID | **Ancora aperto, invariato**: tenuto verbatim, come nel JSON |
| **R10** — variante «`?` per le posizioni non modellate» nella `numbering-table` | **Aperto, non implementato**: da confermare. Adottata l'alternativa 3 (soli interi 1…N, senza `?`). Un'eventuale modifica va fatta in un solo punto, `RnamlExporter.numberingTableTokens` |

Più i punti del design JSON: **Q1** (`authSeqId` non reale per RNApolis senza riferimento — il più importante per il JSON; dalla 0.3.0 non incide più sull'RNAML, che non scrive il numero d'autore), **Q4** (duplicazione `header`/formato `pdbId`, non applicabile qui dato che `header` non si esporta in RNAML).

---

## 10. Appendice — il DTD RNAML reale (trascrizione integrale)

Il testo del DTD è nel file [`rnaml.dtd`](rnaml.dtd), l'unica copia nel repository; è lo stesso file usato dai test di validazione (§1.3).

Fonte: PDF del DTD RNAML (Waugh et al. 2002), reperito e reso leggibile. Le dichiarazioni `<!ELEMENT>` e `<!ATTLIST>` sono trascritte per intero e confrontate con il PDF; i commenti sono in parte abbreviati o annotati per questo progetto (ad es. «Not used in this project»).
