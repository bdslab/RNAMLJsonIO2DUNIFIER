/*
 * Copyright 2026 Francesco Palozzi
 *
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
 *
 *     http://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 */

package it.unicam.cs.bdslab.rna2dunifier.exporter;

import it.unicam.cs.bdslab.rna2dunifier.models.AnalysisProvenance;
import it.unicam.cs.bdslab.rna2dunifier.models.BasePairInteraction;
import it.unicam.cs.bdslab.rna2dunifier.models.EnrichedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.ExtendedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.ResidueId;
import it.unicam.cs.bdslab.rna2dunifier.models.StackingInteraction;
import java.io.StringWriter;
import java.time.Instant;
import java.time.ZoneOffset;
import java.time.ZonedDateTime;
import java.util.IdentityHashMap;
import java.util.Map;
import java.util.SortedMap;
import javax.xml.parsers.DocumentBuilder;
import javax.xml.parsers.DocumentBuilderFactory;
import javax.xml.transform.OutputKeys;
import javax.xml.transform.Transformer;
import javax.xml.transform.TransformerFactory;
import javax.xml.transform.dom.DOMSource;
import javax.xml.transform.stream.StreamResult;
import org.w3c.dom.Document;
import org.w3c.dom.Element;

/**
 * Exports an {@link EnrichedRNASecondaryStructure} to RNAML (Waugh et al. 2002, <i>RNA</i>
 * 8:707-717), per the mapping in {@code docs/design/rnaml-export/rnaml-mapping-spec.md} and the
 * real DTD transcribed there in full (Task 18).
 *
 * <p>A document represents one tool's analysis of one structure, written as a single
 * {@code <molecule>} (no {@code <interactions>} element, no inter-chain placement logic: the
 * model carries a single {@code authAsymId} per document since Task 17, and {@code interChain}
 * itself was removed from the model in Task 16). The exporter only writes to element/attribute
 * slots that exist in the real DTD: there is no extension mechanism (the relators rejected the
 * structured-{@code comment} proposal from the 0.1.0 design), so {@code saengerClassification},
 * stacking {@code topology}, the chain letter ({@code authAsymId}), and {@code insertionCode}
 * have no RNAML representation and are simply not written — they remain JSON-only (see the
 * mapping spec, §5.7, for the full list and rationale). Base triples are
 * excluded entirely (relator decision), so {@link EnrichedRNASecondaryStructure#getBaseTripleInteractions()}
 * is not read by this class at all.
 *
 * @author Leonardo Castignani
 * @see EnrichedRNASecondaryStructure
 * @see JsonExporter
 */
public class RnamlExporter {

    private static final String RNAML_VERSION = "1.1";
    private static final String DOCTYPE_DECLARATION = "<!DOCTYPE rnaml SYSTEM \"rnaml.dtd\">";

    /**
     * Exports the given enriched structure to an RNAML XML document, as a string.
     *
     * @param enriched the structure to export (one tool's analysis of one structure)
     * @return the RNAML document, including the XML declaration and DOCTYPE
     */
    public String export(EnrichedRNASecondaryStructure enriched) {
        try {
            Document doc = newDocument();

            Element rnaml = doc.createElement("rnaml");
            rnaml.setAttribute("version", RNAML_VERSION);
            doc.appendChild(rnaml);

            Map<ResidueId, Integer> positionOf = buildPositionIndex(enriched);
            Element molecule = buildMolecule(doc, enriched, positionOf);
            rnaml.appendChild(molecule);

            String pdbId = enriched.getSource().getHeaderInfo().get("PDB ID");
            if (pdbId != null) {
                rnaml.appendChild(buildDatabaseEntry(doc, pdbId));
                molecule.setAttribute("database-ids", "db1");
            }

            rnaml.appendChild(buildAnalysis(doc, enriched.getProvenance()));
            molecule.setAttribute("analysis-ids", "an1");

            return serialize(doc);
        } catch (Exception e) {
            // DOM construction here never involves parsing untrusted input or external
            // resources, so any failure is a bug in this method, not a data problem.
            throw new IllegalStateException("Unexpected failure building the RNAML export document", e);
        }
    }

    private Document newDocument() throws Exception {
        DocumentBuilderFactory factory = DocumentBuilderFactory.newInstance();
        DocumentBuilder builder = factory.newDocumentBuilder();
        return builder.newDocument();
    }

    // ------------------------------------------------------------------ molecule / sequence

    private Element buildMolecule(Document doc, EnrichedRNASecondaryStructure enriched, Map<ResidueId, Integer> positionOf) {
        Element molecule = doc.createElement("molecule");
        molecule.setAttribute("id", "mol1");
        molecule.appendChild(buildSequence(doc, enriched));
        molecule.appendChild(buildStructureElement(doc, enriched, positionOf));
        return molecule;
    }

    private Element buildSequence(Document doc, EnrichedRNASecondaryStructure enriched) {
        ExtendedRNASecondaryStructure source = enriched.getSource();
        SortedMap<Integer, ResidueId> byPosition = enriched.getResidueByPosition();
        String reportedSequence = source.getSequence();
        boolean hasReportedSequence = reportedSequence != null && !reportedSequence.isEmpty();

        int length = hasReportedSequence
            ? reportedSequence.length()
            : (byPosition.isEmpty() ? 0 : byPosition.lastKey() + 1);

        Element sequence = doc.createElement("sequence");

        // Two separate <numbering-system> elements (DTD: sequence allows numbering-system*, but
        // a single numbering-system's content is EITHER numbering-range* OR numbering-table, not
        // both): one for the molecule's overall extent, one for the tool-reported residue
        // numbers. Neither claims used-in-file="true": the numbering actually used throughout
        // this document is the default 1..length ordinal ("position"), per the DTD's own stated
        // default semantics for numbering-system.
        Element rangeSystem = doc.createElement("numbering-system");
        rangeSystem.setAttribute("id", "num1");
        rangeSystem.setAttribute("used-in-file", "false");
        Element range = doc.createElement("numbering-range");
        range.appendChild(textElement(doc, "start", "1"));
        range.appendChild(textElement(doc, "end", String.valueOf(length)));
        rangeSystem.appendChild(range);
        sequence.appendChild(rangeSystem);

        Element tableSystem = doc.createElement("numbering-system");
        tableSystem.setAttribute("id", "num2");
        tableSystem.setAttribute("used-in-file", "false");
        Element table = doc.createElement("numbering-table");
        table.setAttribute("length", String.valueOf(length));
        // Deviation from the DTD's declared type ("space delimited integers"): positions the
        // tool does not report a residue number for are written as "?", not a token-shaped
        // value we would otherwise have to invent. The DTD only declares numbering-table as
        // CDATA (#PCDATA), so nothing validates the token type anyway — see the mapping spec,
        // §4, for the full rationale. Wrapping every 10 tokens is purely cosmetic and safe here,
        // since whitespace is only ever a token separator for this element (unlike seq-data).
        table.appendChild(doc.createTextNode(wrapTokens(numberingTableTokens(byPosition, length), 10)));
        tableSystem.appendChild(table);
        sequence.appendChild(tableSystem);

        Element seqData = doc.createElement("seq-data");
        // No cosmetic whitespace here (unlike numbering-table above): every character of
        // #PCDATA is data for seq-data, so inserting line breaks or spaces would corrupt the
        // sequence for any reader that does not know to strip them back out.
        seqData.appendChild(doc.createTextNode(seqDataLetters(reportedSequence, hasReportedSequence, byPosition, length)));
        sequence.appendChild(seqData);

        Element seqAnnotation = buildSeqAnnotation(doc, byPosition);
        if (seqAnnotation != null) {
            sequence.appendChild(seqAnnotation);
        }

        return sequence;
    }

    /** One token per 1-based position 1..length: the tool-reported authSeqId, or "?" if unknown. */
    private String numberingTableTokens(SortedMap<Integer, ResidueId> byPosition, int length) {
        StringBuilder sb = new StringBuilder();
        for (int position = 1; position <= length; position++) {
            if (position > 1) sb.append(' ');
            ResidueId residue = byPosition.get(position - 1);
            Integer authSeqId = residue != null ? residue.getAuthSeqId() : null;
            if (authSeqId == null) {
                sb.append('?');
            } else {
                sb.append(authSeqId);
            }
        }
        return sb.toString();
    }

    /**
     * One letter per 1-based position 1..length. If the tool reports a full sequence, it is
     * used verbatim (already IUPAC-normalised by the parser, like the BPSEQ export). Otherwise,
     * each position falls back to its own residue's {@code residueName} when that is exactly
     * one of A/C/G/U, and to the IUPAC code {@code N} ("G|A|U|C", i.e. unknown) everywhere
     * else — both for genuinely unreferenced positions and for non-standard residues. Nothing
     * is ever deduced beyond what the tool already reported for that specific residue.
     */
    private String seqDataLetters(
        String reportedSequence,
        boolean hasReportedSequence,
        SortedMap<Integer, ResidueId> byPosition,
        int length
    ) {
        if (hasReportedSequence) {
            return reportedSequence;
        }
        StringBuilder sb = new StringBuilder(length);
        for (int position = 1; position <= length; position++) {
            ResidueId residue = byPosition.get(position - 1);
            String name = residue != null ? residue.getResidueName() : null;
            sb.append(isStandardBase(name) ? name : "N");
        }
        return sb.toString();
    }

    private boolean isStandardBase(String residueName) {
        return "A".equals(residueName) || "C".equals(residueName) || "G".equals(residueName) || "U".equals(residueName);
    }

    /** {@code <seq-annotation>}, only if at least one residue needs a {@code <modification>}. */
    private Element buildSeqAnnotation(Document doc, SortedMap<Integer, ResidueId> byPosition) {
        Element seqAnnotation = doc.createElement("seq-annotation");
        boolean any = false;
        for (Map.Entry<Integer, ResidueId> entry : byPosition.entrySet()) {
            String residueName = entry.getValue().getResidueName();
            if (residueName == null || isStandardBase(residueName)) continue;
            any = true;
            Element modification = doc.createElement("modification");
            modification.appendChild(buildBaseId(doc, entry.getKey() + 1));
            modification.appendChild(textElement(doc, "modified-type", residueName));
            seqAnnotation.appendChild(modification);
        }
        return any ? seqAnnotation : null;
    }

    // ------------------------------------------------------------------ structure / model

    private Element buildStructureElement(Document doc, EnrichedRNASecondaryStructure enriched, Map<ResidueId, Integer> positionOf) {
        Element structure = doc.createElement("structure");
        Element model = doc.createElement("model");
        model.setAttribute("id", "model1");

        Element strAnnotation = doc.createElement("str-annotation");
        for (BasePairInteraction bp : enriched.getBasePairInteractions()) {
            strAnnotation.appendChild(buildBasePair(doc, bp, positionOf));
        }
        for (StackingInteraction st : enriched.getStackingInteractions()) {
            strAnnotation.appendChild(buildBaseStack(doc, st, positionOf));
        }
        model.appendChild(strAnnotation);
        structure.appendChild(model);
        return structure;
    }

    /**
     * {@code <base-pair>}: {@code base-id-5p} is the residue with the smaller position,
     * {@code base-id-3p} the one with the larger (the DTD's {@code 5p}/{@code 3p} names assert
     * a polarity the model does not guarantee; see the mapping spec, M5). Each edge follows its
     * own residue through the reordering. {@code bond-orientation} uses the DTD's actual
     * (unenumerated) vocabulary, {@code c}/{@code t} — confirmed by RNAView's real writer, not
     * the {@code cis}/{@code trans} of the 0.1.0 hypothesis. {@code strand-orientation} is a
     * confirmed native element (not a {@code comment} guess as in 0.1.0).
     */
    private Element buildBasePair(Document doc, BasePairInteraction bp, Map<ResidueId, Integer> positionOf) {
        int firstPos = resolvePosition(positionOf, bp.getFirstResidue());
        int secondPos = resolvePosition(positionOf, bp.getSecondResidue());
        boolean firstIs5p = firstPos <= secondPos;
        int pos5p = firstIs5p ? firstPos : secondPos;
        int pos3p = firstIs5p ? secondPos : firstPos;
        String edge5p = firstIs5p ? bp.getFirstEdge() : bp.getSecondEdge();
        String edge3p = firstIs5p ? bp.getSecondEdge() : bp.getFirstEdge();

        Element basePair = doc.createElement("base-pair");
        Element id5p = doc.createElement("base-id-5p");
        id5p.appendChild(buildBaseId(doc, pos5p));
        basePair.appendChild(id5p);
        Element id3p = doc.createElement("base-id-3p");
        id3p.appendChild(buildBaseId(doc, pos3p));
        basePair.appendChild(id3p);
        if (edge5p != null) basePair.appendChild(textElement(doc, "edge-5p", edge5p));
        if (edge3p != null) basePair.appendChild(textElement(doc, "edge-3p", edge3p));
        String bondOrientation = toRnamlBondOrientation(bp.getCisTransOrientation());
        if (bondOrientation != null) basePair.appendChild(textElement(doc, "bond-orientation", bondOrientation));
        if (bp.getStrandOrientation() != null) {
            basePair.appendChild(textElement(doc, "strand-orientation", bp.getStrandOrientation()));
        }
        return basePair;
    }

    /** {@code "cis"} → {@code "c"}, {@code "trans"} → {@code "t"} (the DTD's real, unenumerated vocabulary). */
    private String toRnamlBondOrientation(String cisTransOrientation) {
        if ("cis".equals(cisTransOrientation)) return "c";
        if ("trans".equals(cisTransOrientation)) return "t";
        return null;
    }

    /** {@code <base-stack>}: two unordered {@code <base-id>} (no 5p/3p polarity in the DTD). */
    private Element buildBaseStack(Document doc, StackingInteraction st, Map<ResidueId, Integer> positionOf) {
        Element baseStack = doc.createElement("base-stack");
        baseStack.appendChild(buildBaseId(doc, resolvePosition(positionOf, st.getFirstResidue())));
        baseStack.appendChild(buildBaseId(doc, resolvePosition(positionOf, st.getSecondResidue())));
        return baseStack;
    }

    private Element buildBaseId(Document doc, int position) {
        Element baseId = doc.createElement("base-id");
        baseId.appendChild(textElement(doc, "position", String.valueOf(position)));
        return baseId;
    }

    // ------------------------------------------------------------------ database-entry / analysis

    private Element buildDatabaseEntry(Document doc, String pdbId) {
        Element databaseEntry = doc.createElement("database-entry");
        databaseEntry.setAttribute("id", "db1");
        databaseEntry.appendChild(textElement(doc, "database", "PDB"));
        databaseEntry.appendChild(textElement(doc, "entry", pdbId));
        return databaseEntry;
    }

    private Element buildAnalysis(Document doc, AnalysisProvenance provenance) {
        Element analysis = doc.createElement("analysis");
        analysis.setAttribute("id", "an1");

        Element program = doc.createElement("program");
        program.appendChild(textElement(doc, "prog-name", provenance.getToolName()));
        if (provenance.getToolVersion() != null) {
            program.appendChild(textElement(doc, "prog-version", provenance.getToolVersion()));
        }
        analysis.appendChild(program);
        analysis.appendChild(buildDate(doc, provenance.getExecutionDate()));
        return analysis;
    }

    /**
     * {@code <date>}: the DTD wants day/month/year as separate integers, not an ISO-8601
     * string, so {@code executionDate} is parsed here. {@code executionDate} is always a valid
     * {@link Instant}-formatted string generated by {@code RnaModelEnricher} (never tool input,
     * never null), so a parse failure here is an implementation bug, not a data problem — it is
     * allowed to propagate rather than silently omitting the date.
     */
    private Element buildDate(Document doc, String executionDate) {
        ZonedDateTime dateTime = Instant.parse(executionDate).atZone(ZoneOffset.UTC);
        Element date = doc.createElement("date");
        date.appendChild(textElement(doc, "day", String.valueOf(dateTime.getDayOfMonth())));
        date.appendChild(textElement(doc, "month", String.valueOf(dateTime.getMonthValue())));
        date.appendChild(textElement(doc, "year", String.valueOf(dateTime.getYear())));
        return date;
    }

    // ------------------------------------------------------------------ position resolution

    /**
     * Builds the reverse index from a {@link ResidueId} instance to its 1-based "position", by
     * reference identity. Same technique as {@code JsonExporter} (duplicated here, not shared,
     * so this class does not depend on {@code JsonExporter}'s internals): see
     * {@link EnrichedRNASecondaryStructure#getResidueByPosition()} for why reference equality is
     * both sufficient and deliberate, instead of adding {@code equals()}/{@code hashCode()} to
     * {@link ResidueId}.
     */
    private Map<ResidueId, Integer> buildPositionIndex(EnrichedRNASecondaryStructure enriched) {
        Map<ResidueId, Integer> positionOf = new IdentityHashMap<>();
        for (Map.Entry<Integer, ResidueId> entry : enriched.getResidueByPosition().entrySet()) {
            positionOf.put(entry.getValue(), entry.getKey() + 1);
        }
        return positionOf;
    }

    private int resolvePosition(Map<ResidueId, Integer> positionOf, ResidueId residue) {
        Integer position = positionOf.get(residue);
        if (position == null) {
            throw new IllegalStateException(
                "Residue referenced by an interaction is not registered in residueByPosition: " + residue
            );
        }
        return position;
    }

    // ------------------------------------------------------------------ small helpers

    private Element textElement(Document doc, String name, String text) {
        Element element = doc.createElement(name);
        element.setTextContent(text);
        return element;
    }

    /** Joins {@code tokens} (already space-separated) into lines of {@code perLine} tokens each. */
    private String wrapTokens(String spaceSeparatedTokens, int perLine) {
        if (spaceSeparatedTokens.isEmpty()) return "";
        String[] tokens = spaceSeparatedTokens.split(" ");
        StringBuilder sb = new StringBuilder();
        for (int i = 0; i < tokens.length; i++) {
            if (i > 0) sb.append((i % perLine == 0) ? '\n' : ' ');
            sb.append(tokens[i]);
        }
        return sb.toString();
    }

    private String serialize(Document doc) throws Exception {
        TransformerFactory transformerFactory = TransformerFactory.newInstance();
        Transformer transformer = transformerFactory.newTransformer();
        transformer.setOutputProperty(OutputKeys.OMIT_XML_DECLARATION, "yes");
        transformer.setOutputProperty(OutputKeys.INDENT, "yes");
        transformer.setOutputProperty("{http://xml.apache.org/xslt}indent-amount", "2");

        StringWriter body = new StringWriter();
        transformer.transform(new DOMSource(doc), new StreamResult(body));

        // Prepend the XML declaration and DOCTYPE ourselves (matching the established facsimile
        // convention: "<?xml version=\"1.0\"?>", no encoding attribute) instead of leaving them
        // to the transformer, and force "\n" line endings regardless of the platform this runs
        // on (the JDK's transformer already emits "\n", but normalising is cheap insurance).
        String normalizedBody = body.toString().replace("\r\n", "\n");
        return "<?xml version=\"1.0\"?>\n" + DOCTYPE_DECLARATION + "\n" + normalizedBody;
    }
}
