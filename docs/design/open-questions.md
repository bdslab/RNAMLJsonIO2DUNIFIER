# Punti aperti per l'incontro con i relatori

Documento unico di riferimento per la discussione. Raccoglie **tutti** i punti aperti dei due design: JSON (Task 14, punti **Q1-Q5**) e RNAML (Task 15, punti **R1-R9**). Ogni punto è autosufficiente: contesto, evidenza, opzioni, raccomandazione, cosa succede se non si decide.

| | |
|---|---|
| **Data** | 2026-09-19 |
| **Base** | `dev` @ `148a01c` |
| **Documenti** | [design JSON](json-export/json-schema-spec.md) · [design RNAML](rnaml-export/rnaml-mapping-spec.md) |
| **Regola** | nessun exporter (né JSON né RNAML) viene implementato prima dell'approvazione dei relatori su **entrambi** gli schemi |

---

## 0. Quadro sintetico

| ID | Tema | Decisione richiesta | Default se non si decide | Blocca |
|---|---|---|---|---|
| **R1** | DTD esatto di RNAML non verificato | fornire `rnaml.dtd` o una fonte autorevole | fac-simile con elementi marcati `[H]` | **ogni** implementazione RNAML |
| **Q1** | `authSeqId` errato per FR3D, Barnaba, RNApolis | correggere i listener prima degli exporter? | esportare con avvertenza | correttezza dei valori in **entrambi** i formati |
| **R2** | Molecola RNAML a lunghezza piena vs sparsa | scegliere la costruzione | lunghezza piena con marcatori `N`/`?` | exporter RNAML |
| **R3** | Meccanismo di estensione dei campi senza slot | approvare il `comment` strutturato o alternativa | `comment` strutturato | exporter RNAML |
| **Q3** | Provenienza inline o a livello documento (JSON) | scegliere | inline (RNAML già a livello documento) | schema JSON |
| **Q2** | Segnaposto dei tool tenuti verbatim (`?`, `--`) | uniformare a `null` nei listener? | verbatim | schema JSON e RNAML (valori) |
| **R4** | Vocabolario di `bond-orientation`; slot nativi probabili | confermare valori ed elementi | `cis`/`trans`; `comment` | fac-simile RNAML |
| **R5** | Attributi obbligatori nel DTD | cosa scrivere se `#REQUIRED` | ometterli | validità RNAML |
| **R6** | Ordine `5p`/`3p` e ordine originale delle coppie | approvare il riordino per posizione | riordino | exporter RNAML |
| **R7** | Provenienza per-documento in RNAML; `executionDate` | approvare | `analysis` unico | exporter RNAML |
| **R8** | Multi-catena non coperto da campioni | fornire un campione / definire la regola | regola provvisoria | JSON e RNAML |
| **R9** | `pdbId` di FR3D (`1YMO_A`) non è un PDB ID | tenere verbatim? | verbatim | JSON e RNAML |
| **Q4** | `header` duplica campi promossi; `pdbId` eterogeneo | tenere così? | tenere | schema JSON |
| **Q5** | `position` 1-based; solo residui referenziati | confermare | confermato | schema JSON |

### Ordine di discussione consigliato

1. **R1** — sblocca o ridimensiona tutto il resto di RNAML; il relatore potrebbe avere il DTD.
2. **Q1** — riguarda la correttezza dei dati, non il formato; conviene deciderlo prima di scrivere qualunque exporter.
3. **R2 e R3** — le due scelte strutturali dell'exporter RNAML.
4. **Q3 e Q2** — scelte di forma dello schema JSON, rapide.
5. Il resto (R4-R9, Q4, Q5): conferme di default, in blocco.

---

## A. Punti emersi dal design JSON (Task 14)

### Q1 — `authSeqId` non è il numero di residuo reale per FR3D, Barnaba, RNApolis

**Contesto.** Per questi tre tool il listener non imposta `authSeqId` e `RnaModelEnricher` lo deriva come `position + 1` (fallback del WP5 #3). Il valore è sbagliato ogni volta che la numerazione reale non parte da 1 o non è densa, e né il JSON né RNAML possono segnalarlo.

**Evidenza (dati reali).**
- **FR3D `2K95_A`**: la prima coppia del file è fra i residui reali **111 e 179** (`seq_id1: "111"`, `seq_id2: "179"`); il modello li rappresenta come `authSeqId` **15 e 31**. `JSONFr3dListener` imposta sul `ResidueId` solo `residueName`: `seq_id1/2` servono solo per costruire le posizioni.
- **Barnaba `4PLX_A`**: la sequenza nel file inizia con `G_2_0` (residuo reale **2**); il modello dà `authSeqId = 1` alla prima posizione. Sfasamento già dall'inizio (verificato solo lì; cresce se ci sono salti di numerazione).
- **RNApolis**: il formato `.3db` (dot-bracket + sequenza) non contiene numerazione: il fallback è l'unica possibilità.
- Per V, M, N, X `authSeqId` è riportato dal tool ed è corretto.

**Opzioni.**
- **A (consigliata)** — task preliminare agli exporter: far leggere ai listener FR3D e Barnaba il numero di residuo che già ricevono. Per RNApolis lasciare il fallback documentato, oppure `null`.
- **B** — esportare com'è, documentando il limite.
- **C** — aggiungere un flag di origine (`authSeqIdDerived`): modifica al modello e a entrambi gli schemi; non necessaria se si sceglie A.

**Impatto RNAML.** In RNAML il campo ha uno slot nativo (`numbering-table`, "sequence number in pdb file"): un numero sbagliato lì è più evidente che in un campo JSON qualunque.

**Regola.** L'exporter non corregge il valore da solo: due fonti di verità.

**Se non si decide:** opzione B.

### Q2 — segnaposto dei tool conservati verbatim, in modo incoerente con Saenger

**Contesto.** Nel WP4 #12 i marcatori "non applicabile" (`n/a` di RNAview, `--` di x3dna) di Saenger sono stati mappati a `null`. Restano invece verbatim:
- `insertionCode = "?"` per bpnet (su tutti i suoi residui): `?` è il segnaposto "sconosciuto" di mmCIF, non un codice di inserzione;
- `originalLabel = "--"` per x3dna sulle coppie senza nome (nell'[esempio x3dna](json-export/examples/1YMO_A.x3dna.subset.example.json) è la coppia 5-27).

**Raccomandazione.** Stessa regola del WP4 #12 (→ `null`), applicata **nel listener/enricher**, non nell'exporter. Per il primo serve conferma esplicita: la scelta del WP5 #3 era "come da audit".

**Se non si decide:** i due valori escono verbatim in entrambi i formati.

### Q3 — provenienza inline o promossa a livello di documento (JSON)

**Contesto.** Con un solo tool per documento, `toolName`/`toolVersion`/`executionDate` sono identici in ogni interazione, e `annotationType` è già determinato dall'array che la contiene.

**Evidenza.** Misurato sui 54 documenti: 135 byte per interazione, il **30% dei byte totali**. L'esplicito `null` costa un altro +30% (2,64 MB contro 2,03 MB); il documento più grande (Barnaba `3J6B`) pesa ~825 KB.

**Opzioni.** (a) **inline** in ogni interazione: rispecchia `Interaction.getProvenance()` e la richiesta di avere la provenienza su ogni coppia; (b) blocco `analysis` unico a livello di documento, con regola di export "tutte le interazioni hanno la stessa provenienza, altrimenti errore": elimina quel 30%, ma la provenienza per-interazione va ricostruita in lettura.

**Raccomandazione.** (a) come default nel JSON; se la dimensione conta più della fedeltà 1:1, (b). **Coerenza fra formati:** la proposta RNAML usa già (b) (M8); scegliere (b) anche per il JSON renderebbe i due allineati.

**Se non si decide:** (a).

### Q4 — `header` duplica campi promossi; formato di `pdbId` non omogeneo

`header` è la copia verbatim di `headerInfo` e ripete `PDB ID`/`Tool Version`, già promossi a `structure.pdbId`/`provenance.toolVersion`. Consigliato tenerlo così (lossless, 2 righe di overhead). Inoltre `pdbId` non è omogeneo fra tool (`"1YMO_A"` FR3D, `"1YMO"` x3dna): coerente con la regola "nessuna normalizzazione", ma un consumatore che unisse documenti di tool diversi dovrà tenerne conto (vedi R9). **Se non si decide:** tenere.

### Q5 — `position` 1-based e tabella dei soli residui referenziati

`position` è 1-based per coincidere con l'indice BPSEQ (l'exporter aggiunge 1 a `Pair.pos`). La tabella `residues` non include i residui privi di interazioni. **Impatto RNAML:** l'exporter RNAML ha bisogno di *tutti* i residui della molecola e per F, V, X la sequenza oggi manca (lacuna dei listener, non dell'exporter): è il problema trattato in R2. **Se non si decide:** confermato.

---

## B. Punti emersi dal design RNAML (Task 15)

### R1 — DTD esatto

**Contesto.** Il DTD originale del 2002 non è recuperabile come testo. Il mapping poggia su tre livelli di evidenza (spec RNAML §1): Figura 1 e testo del paper (nomi dei contenitori), il **writer RNAML reale di RNAView** ([`src/rnaxml-new.c`](https://github.com/rcsb/RNAView/blob/master/src/rnaxml-new.c), letto in questa sessione: prova esistenza e annidamento di ciò che emette, non il DTD) e ipotesi del redattore. Le ricerche web fatte non hanno trovato il DTD.

**Cosa il writer di RNAView ha confermato** rispetto alle ipotesi del brief: `base-pair` con `base-id-5p`/`base-id-3p` (→ `base-id` → `position`), `edge-5p`, `edge-3p`, `bond-orientation`; intra-molecola dentro `molecule/structure/model/str-annotation`, inter-molecola in `interactions/str-annotation` con `molecule-id ref`; `numbering-table` come slot nativo per il numero di residuo PDB; `modification/modified-type` per i residui non standard. **Ha contraddetto** un punto: `bond-orientation` vale `c`/`t`, non `cis`/`trans` (R4).

**Cosa resta da verificare (12 punti).**
1. Obbligatorietà e ordine dei figli di `rnaml`; se `molecule-class` è opzionale (RNAView lo omette) e se `interactions` può mancare.
2. Attributi `#REQUIRED` (RNAView scrive `?` in `model id` e `comment`) — R5.
3. Disponibilità dell'attributo `comment` su `molecule`, `base-stack`, `base-triple`, `analysis`, `database-entry` (visto solo su `base-pair`, `seq-annotation`, `numbering-table`, `secondary-structure-display`).
4. Contenuto interno di `analysis` (ipotizzato: `program`/`prog-name`/`prog-version`).
5. Contenuto interno di `database-entry` (ipotizzato: `database`, `id`).
6. Contenuto interno di `base-stack` e `base-triple` (ipotizzato: due/tre `base-id`).
7. Vocabolario di `bond-orientation` e di `edge-5p`/`edge-3p` — R4.
8. Esistenza e nome di un elemento per l'orientamento del filamento locale e per la "overall base pair geometry" — R4.
9. Semantica esatta di `5p`/`3p` — R6.
10. Tipo dell'attributo `id` di `molecule` (RNAView usa numeri, non validi come `ID` XML: probabilmente `CDATA`).
11. Se una `molecule` può avere più `model` e più `str-annotation`.
12. Contenuto ammesso in `numbering-table` e `seq-data` (marcatori `?` e `N`) — R2.

**Richiesta concreta.** Il file `rnaml.dtd` (o la versione XSD, se esiste) o una fonte autorevole. Con il DTD si può passare da "fac-simile plausibile" a "fac-simile validato" in un solo passo.

**Se non si decide:** i fac-simile restano così, con gli elementi non verificati marcati `[H]` in linea; nessun exporter RNAML può essere dichiarato conforme.

### R2 — molecola RNAML a lunghezza piena o sparsa

**Contesto.** RNAML è centrato sulla molecola (sequenza completa + numerazione); il nostro modello ha una tabella di residui sparsa e, per 4 tool su 7, la sequenza completa. Serve una regola unica di costruzione.

**Opzioni.**
- **F (proposta, M4)** — molecola a lunghezza piena; posizioni = `position` del modello (uguali a JSON e BPSEQ); `N` in `seq-data` e `?` in `numbering-table` per le posizioni non note; `sequenceReported:false` nel `comment` quando il tool non dà la sequenza. Pro: nessuna rinumerazione, la sequenza del tool resta in `seq-data`, coppie confrontabili col JSON. Contro: due segnaposto imposti dal formato, che rompono la regola "niente segnaposto" (spec RNAML §3).
- **S** — molecola sparsa: solo i residui della tabella, posizioni 1..k. Pro: nessun segnaposto. Contro: `position` diversa dal JSON/BPSEQ (serve una lista di corrispondenza nel `comment`); la sequenza completa del tool non trova posto in `seq-data`.

**Costo misurato di F.** Posizioni non toccate da interazioni, sui 54 file: 0 x3dna, 3 FR3D, 27 mc-annotate, 61 RNAView, 62 RNApolis, 78 bpnet, 2.600 Barnaba (di cui 2.247 in `3J6B`; il suo file di solo stacking ha 1.846 `?` su 2.712 posizioni). Nei documenti completi di mc-annotate sono 3 su 47.

**Raccomandazione.** F, con il costo dichiarato. **Se non si decide:** F.

### R3 — meccanismo di estensione dei campi senza slot nativo

**Contesto.** Il vincolo del Task 15 è che nessun campo del modello venga scartato. Senza slot nativo noto restano: `stackingTopology`, `saengerClassification`, `originalLabel`, `confirmedByTool`/`derivedFromPairs`, lettera di catena, `insertionCode`, `executionDate`, chiavi di `header` non promosse. La proposta li mette in un attributo `comment` con sintassi `RNA2DUnifier:{json}` (spec RNAML §7). Un DTD non ammette elementi o attributi estranei, quindi il `comment` è l'unico meccanismo compatibile.

**Alternative.** (a) DTD esteso proprio (`rnaml-r2u.dtd`) con elementi nuovi: pulito ma il documento non è più RNAML standard; (b) file JSON di accompagnamento con i campi estesi: RNAML puro ma due file da tenere allineati; (c) `identity/name` per la catena: slot ipotizzato, semantica impropria.

**Rischio da discutere.** Le triple sono sempre derivate dalle coppie. Un lettore RNAML che ignora i `comment` le vede come triple riportate dal tool: il significato cambia. Mitigazione possibile: metterle in un `str-annotation` a sé con un `comment` esplicativo (dipende da R1, punto 11).

**Raccomandazione.** `comment` strutturato: è l'unica via che mantiene il documento RNAML e perde solo le estensioni per chi le ignora. **Se non si decide:** `comment` strutturato.

### R4 — vocabolario di `bond-orientation`; slot nativi probabili

**Vocabolario.** Il writer di RNAView scrive **`c`/`t`**; il brief (RNA2Dconverter e sintesi terza) dà **`cis`/`trans`**. I fac-simile usano `cis`/`trans`, coerente con modello e JSON, con l'avvertenza in linea. Va confermato con il DTD (R1).

**Slot nativi probabili.**
- **`strandOrientation`**: il paper dice che `base-pair` descrive "the orientation of the glycosidic bond **and local strand**": quasi certamente è lo stesso concetto (parallelo/antiparallelo). Il writer di RNAView non emette nulla del genere; il nome dell'elemento non è noto.
- **`saengerClassification`**: il paper cita "overall base pair geometry": potrebbe essere lo slot; non verificato.
- **`pdbId`, `toolName`, `toolVersion`**: `database-entry` e `analysis` nella Figura 1.

**Se non si decide:** `cis`/`trans` e tutti i campi nel `comment`.

### R5 — attributi obbligatori nel DTD

RNAView scrive `model id="?"` e `comment="?"`: potrebbe essere perché il DTD li dichiara `#REQUIRED` e l'autore non aveva un valore. La nostra regola è **non scrivere segnaposto** (spec RNAML §3). Se sono obbligatori: per `model/@id` abbiamo un valore reale (`modelId`, sempre `1`); per `comment` basta scrivere il nostro `comment` strutturato o una nota umana; per altri attributi non ancora noti servirebbe una decisione caso per caso. **Se non si decide:** omettere.

### R6 — ordine `5p`/`3p` e ordine originale delle coppie

I nomi `base-id-5p`/`base-id-3p` affermano una polarità 5'→3'. Il modello non garantisce che `firstResidue` sia il residuo a 5': su **6 coppie su 176 di bpnet** è il contrario (`firstResidue > secondResidue`); negli altri 6 tool e in tutti gli stacking non succede mai. La proposta (M5) ordina per posizione e fa seguire a ogni residuo la propria edge. Conseguenza: si perde solo *quale dei due era "primo"*, informazione senza altra semantica nel modello. La semantica esatta di `5p`/`3p` nel DTD non è verificata (R1, punto 9): RNAView assegna 5p al numero minore. **Se non si decide:** riordino per posizione.

### R7 — provenienza per-documento in RNAML; `executionDate`

La proposta scrive un solo `analysis` per documento (M8), con la precondizione che tutte le interazioni abbiano la stessa provenienza (l'exporter deve fallire altrimenti). `executionDate` va nel `comment` di `analysis` e non in un ipotetico `prog-date`, la cui semantica (data di rilascio del programma vs data di esecuzione) non è nota. Legato a Q3. **Se non si decide:** `analysis` unico.

### R8 — multi-catena non coperto da alcun campione

Nessuno dei 54 campioni è multi-catena, quindi non sono coperti da dati reali: `interChain = true`, la collocazione in `rnaml/interactions`, il `molecule-id ref`, la numerazione delle posizioni per molecola (RNAML riparte da 1 per molecola) e la collocazione di triple che attraversano catene. La regola del §4 della spec RNAML vale per una catena. FR3D, RNAview, mc-annotate, bpnet e x3dna possono riportare più catene. **Richiesta:** un campione multi-catena reale per ciascun tool possibile, o la conferma di procedere con la regola provvisoria (posizioni per molecola da definire al primo campione).

### R9 — `pdbId` di FR3D non è un PDB ID

FR3D riporta `"1YMO_A"` nel campo `pdb_id`: è l'identificativo del file (con suffisso di catena), non un PDB ID. Metterlo in `database-entry` come `database=PDB` (RNAML) o in `structure.pdbId` (JSON) sarebbe semanticamente improprio. Coerente con "nessuna normalizzazione", la proposta lo lascia verbatim. Alternativa: normalizzare nel listener (`1YMO`) — ma sarebbe un valore derivato. **Se non si decide:** verbatim.

---

## C. Impatti incrociati fra i due formati

| Punto | Effetto sull'altro formato |
|---|---|
| Q1 (`authSeqId`) | in RNAML finisce in `numbering-table`, slot nativo che si chiama "sequence number in pdb file" |
| Q3 (provenienza) | RNAML è già a livello documento; scegliere (b) nel JSON li allinea |
| Q5 / R2 (residui e sequenza) | il JSON lascia `sequence = null` e non riempie mai; RNAML per essere una molecola valida **deve** riempire con `N`/`?` — è l'unica differenza sostanziale di fedeltà fra i due formati |
| Assenza di valore | JSON: `null` esplicito; RNAML: elemento/chiave omessi (spec RNAML §3). Differenza voluta, il round-trip è verificato |
| Q2 (segnaposto) | qualunque decisione si applica ai listener e vale per entrambi |

---

## D. Rilievi minori (nessuna decisione richiesta)

- Il Javadoc di `ResidueId.getPdbId()` dice che solo FR3D lo riporta; dal WP5 #6 lo riporta anche x3dna (variante *full*). Da aggiornare in un commit a parte (questi task non toccano `src/main`).
- Il Javadoc di `ExtendedRNASecondaryStructure.canonical` dice "cWW o tWW", ma `BondType.isCanonical()` è vero solo per `cWW`. Non influisce sugli exporter. Risolto nel task #27 (Javadoc corretto: solo cWW).
- Nessun campione contiene insieme `pdbId` e `toolVersion` per x3dna (sono in due varianti JSON diverse).
- `interChain = true` non compare in nessun campione (vedi R8).

## E. Già deciso dai relatori — non riaprire

- `modelId` `1` senza riferimento (unico default inventato autorizzato, incontro 07/09); con un riferimento, il `modelNumber` del riferimento.
- Esclusi: acqua/ioni, ordine di pseudoknot, tipo di loop, eliche numerate, confidence score/E-value, stacking coassiale, motivi terziari ricorrenti, metodo sperimentale/risoluzione/organismo/assemblaggio biologico, secondo intero di Barnaba. Di conseguenza in RNAML restano non popolati `helix`, `pseudoknot`, `single-strand`, `model-info`, `taxonomy` (spec RNAML §5.7).
- Nessun exporter prima dell'approvazione su entrambi gli schemi.
