/*
 * Copyright 2026 Leonardo Castignani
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

import static org.junit.jupiter.api.Assertions.*;

import it.unicam.cs.bdslab.rna2dunifier.enrichment.RnaModelEnricher;
import it.unicam.cs.bdslab.rna2dunifier.models.AnalysisProvenance;
import it.unicam.cs.bdslab.rna2dunifier.models.BasePairInteraction;
import it.unicam.cs.bdslab.rna2dunifier.models.BondType;
import it.unicam.cs.bdslab.rna2dunifier.models.EnrichedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.ExtendedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.Pair;
import it.unicam.cs.bdslab.rna2dunifier.models.ResidueId;
import it.unicam.cs.bdslab.rna2dunifier.parser.ToolType;
import java.io.ByteArrayInputStream;
import java.io.StringReader;
import java.nio.charset.StandardCharsets;
import java.util.List;
import java.util.Map;
import java.util.regex.Pattern;
import javax.xml.parsers.DocumentBuilder;
import javax.xml.parsers.DocumentBuilderFactory;
import javax.xml.xpath.XPath;
import javax.xml.xpath.XPathConstants;
import javax.xml.xpath.XPathFactory;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;
import org.w3c.dom.Document;
import org.w3c.dom.Node;
import org.w3c.dom.NodeList;
import org.xml.sax.InputSource;

/**
 * Tests for {@link RnamlExporter}, against the real DTD transcribed in
 * {@code docs/design/rnaml-export/rnaml-mapping-spec.md}.
 *
 * <p>{@link #threePairsSharingAResidue()} mirrors {@code JsonExporterTest}'s fixture: two base
 * pairs and one stacking interaction sharing residues, to exercise position resolution in one
 * place; it also sets {@code saengerClassification}/{@code topology}/{@code authAsymId}/
 * {@code insertionCode} to distinctive sentinel values specifically to prove none of them leak
 * anywhere into the RNAML output (no native slot exists for any of them: the
 * structured-{@code comment} extension mechanism of the 0.1.0 design is not used).
 */
@DisplayName("RnamlExporter")
class RnamlExporterTest {

    private static final String SAENGER_SENTINEL = "SAENGER-SENTINEL-XIX";
    private static final String TOPOLOGY_SENTINEL = "TOPOLOGY-SENTINEL-UPWARD";
    private static final String CHAIN_SENTINEL = "CHAIN-SENTINEL-Z9";
    private static final String INSERTION_SENTINEL = "INSERTION-SENTINEL-IC";

    private final RnamlExporter exporter = new RnamlExporter();

    /**
     * A, B, C at positions 0,1,2 (0-based): A-B is cWW/cis, B-C is tWH/trans (both sharing
     * residue B), and A-C is a stacking interaction (sharing residues A and C with the two base
     * pairs). C's residueName is non-standard ("GTP"), to exercise {@code <modification>}.
     */
    private EnrichedRNASecondaryStructure threeResidueStructure() {
        ResidueId a = new ResidueId.Builder()
            .setPdbId("1ABC")
            .setModelId(1)
            .setAuthAsymId(CHAIN_SENTINEL)
            .setAuthSeqId(10)
            .setInsertionCode(INSERTION_SENTINEL)
            .setResidueName("G")
            .build();
        ResidueId b = new ResidueId.Builder()
            .setPdbId("1ABC")
            .setModelId(1)
            .setAuthAsymId(CHAIN_SENTINEL)
            .setAuthSeqId(11)
            .setResidueName("C")
            .build();
        ResidueId c = new ResidueId.Builder()
            .setPdbId("1ABC")
            .setModelId(1)
            .setAuthAsymId(CHAIN_SENTINEL)
            .setAuthSeqId(12)
            .setResidueName("GTP")
            .build();

        Pair ab = new Pair.Builder()
            .setPos1(0)
            .setPos2(1)
            .setType(BondType.LEONTIS_WESTHOF_cWW)
            .setResidue1(a)
            .setResidue2(b)
            .setFirstEdge("W")
            .setSecondEdge("W")
            .setStrandOrientation("antiparallel")
            .setSaengerClassification(SAENGER_SENTINEL)
            .build();
        Pair bc = new Pair.Builder()
            .setPos1(1)
            .setPos2(2)
            .setType(BondType.LEONTIS_WESTHOF_tWH)
            .setResidue1(b)
            .setResidue2(c)
            .setFirstEdge("W")
            .setSecondEdge("H")
            .build();
        Pair ac = new Pair.Builder()
            .setPos1(0)
            .setPos2(2)
            .setType(BondType.STACKING)
            .setResidue1(a)
            .setResidue2(c)
            .setStackingTopology(TOPOLOGY_SENTINEL)
            .build();

        ExtendedRNASecondaryStructure structure = new ExtendedRNASecondaryStructure.Builder()
            .setSequence("")
            .addPair(ab)
            .addPair(bc)
            .addPair(ac)
            .addHeaderInfo("PDB ID", "1ABC")
            .addHeaderInfo("Tool Version", "v1.0")
            .build();

        return RnaModelEnricher.enrich(structure, ToolType.X3DNA, "2026-01-01T00:00:00Z");
    }

    private Document parse(String xml) throws Exception {
        DocumentBuilderFactory factory = DocumentBuilderFactory.newInstance();
        // The external DTD is deliberately not loaded: validation against it is done in
        // RnamlExporterWellFormednessTest, while this test checks the form and the contents.
        factory.setFeature("http://apache.org/xml/features/nonvalidating/load-external-dtd", false);
        DocumentBuilder builder = factory.newDocumentBuilder();
        builder.setEntityResolver((publicId, systemId) -> new InputSource(new StringReader("")));
        return builder.parse(new ByteArrayInputStream(xml.getBytes(StandardCharsets.UTF_8)));
    }

    private String text(Document doc, String xpath) throws Exception {
        XPath xp = XPathFactory.newInstance().newXPath();
        return (String) xp.evaluate(xpath, doc, XPathConstants.STRING);
    }

    private NodeList nodes(Document doc, String xpath) throws Exception {
        XPath xp = XPathFactory.newInstance().newXPath();
        return (NodeList) xp.evaluate(xpath, doc, XPathConstants.NODESET);
    }

    @Test
    @DisplayName("well-formed XML, root <rnaml version=\"1.1\">, with the DOCTYPE declaration")
    void wellFormedWithCorrectRootAndDoctype() throws Exception {
        String xml = exporter.export(threeResidueStructure());

        assertTrue(xml.startsWith("<?xml version=\"1.0\"?>\n<!DOCTYPE rnaml SYSTEM \"rnaml.dtd\">\n"));
        Document doc = parse(xml);
        assertEquals("rnaml", doc.getDocumentElement().getTagName());
        assertEquals("1.1", doc.getDocumentElement().getAttribute("version"));
    }

    @Test
    @DisplayName("saengerClassification, topology, the chain letter, and insertionCode have no native slot: never written")
    void fieldsWithoutNativeSlotNeverAppear() throws Exception {
        String xml = exporter.export(threeResidueStructure());

        assertFalse(xml.contains(SAENGER_SENTINEL), "saengerClassification must not appear anywhere");
        assertFalse(xml.contains(TOPOLOGY_SENTINEL), "stacking topology must not appear anywhere");
        assertFalse(xml.contains(CHAIN_SENTINEL), "the chain letter (authAsymId) must not appear anywhere");
        assertFalse(xml.contains(INSERTION_SENTINEL), "insertionCode must not appear anywhere");
    }

    @Test
    @DisplayName("no base-triple is ever written")
    void noBaseTripleEverWritten() throws Exception {
        Document doc = parse(exporter.export(threeResidueStructure()));
        assertEquals(0, doc.getElementsByTagName("base-triple").getLength());
    }

    @Test
    @DisplayName("every id attribute is a valid XML Name (does not start with a digit)")
    void everyIdAttributeIsAValidXmlName() throws Exception {
        Document doc = parse(exporter.export(threeResidueStructure()));
        NodeList idAttributes = nodes(doc, "//@id");
        assertTrue(idAttributes.getLength() > 0, "expected at least one id attribute");
        Pattern xmlName = Pattern.compile("^[A-Za-z_][A-Za-z0-9_.-]*$");
        for (int i = 0; i < idAttributes.getLength(); i++) {
            String value = idAttributes.item(i).getNodeValue();
            assertTrue(xmlName.matcher(value).matches(), "not a valid XML Name: " + value);
        }
    }

    @Test
    @DisplayName("base-pair: 5p/3p ordered by position, edges follow their own residue, bond-orientation is c/t, strand-orientation only when reported")
    void basePairFieldsMapCorrectly() throws Exception {
        Document doc = parse(exporter.export(threeResidueStructure()));
        NodeList basePairs = doc.getElementsByTagName("base-pair");
        assertEquals(2, basePairs.getLength());

        // ab: cWW/cis, positions 1,2 (already in 5p/3p order), strandOrientation reported.
        Node ab = basePairs.item(0);
        assertEquals("1", text(doc, "base-id-5p/base-id/position", ab));
        assertEquals("2", text(doc, "base-id-3p/base-id/position", ab));
        assertEquals("W", text(doc, "edge-5p", ab));
        assertEquals("W", text(doc, "edge-3p", ab));
        assertEquals("c", text(doc, "bond-orientation", ab));
        assertEquals("antiparallel", text(doc, "strand-orientation", ab));

        // bc: tWH/trans, positions 2,3, no strandOrientation reported -> no <strand-orientation>.
        Node bc = basePairs.item(1);
        assertEquals("2", text(doc, "base-id-5p/base-id/position", bc));
        assertEquals("3", text(doc, "base-id-3p/base-id/position", bc));
        assertEquals("W", text(doc, "edge-5p", bc));
        assertEquals("H", text(doc, "edge-3p", bc));
        assertEquals("t", text(doc, "bond-orientation", bc));
        assertEquals(0, nodes(doc, "strand-orientation", bc).getLength());
    }

    @Test
    @DisplayName("base-stack: the two positions, unordered, no topology element")
    void baseStackFieldsMapCorrectly() throws Exception {
        Document doc = parse(exporter.export(threeResidueStructure()));
        NodeList baseStacks = doc.getElementsByTagName("base-stack");
        assertEquals(1, baseStacks.getLength());
        Node stack = baseStacks.item(0);
        NodeList baseIds = ((org.w3c.dom.Element) stack).getElementsByTagName("base-id");
        assertEquals(2, baseIds.getLength());
        assertEquals("1", text(doc, "position", baseIds.item(0)));
        assertEquals("3", text(doc, "position", baseIds.item(1)));
    }

    @Test
    @DisplayName("database-entry (PDB id) and analysis (program + date) at document level")
    void databaseEntryAndAnalysis() throws Exception {
        Document doc = parse(exporter.export(threeResidueStructure()));

        assertEquals(1, doc.getElementsByTagName("database-entry").getLength());
        assertEquals("PDB", text(doc, "//database-entry/database"));
        assertEquals("1ABC", text(doc, "//database-entry/entry"));

        assertEquals(1, doc.getElementsByTagName("analysis").getLength());
        assertEquals("X3DNA", text(doc, "//analysis/program/prog-name"));
        assertEquals("v1.0", text(doc, "//analysis/program/prog-version"));
        assertEquals("1", text(doc, "//analysis/date/day"));
        assertEquals("1", text(doc, "//analysis/date/month"));
        assertEquals("2026", text(doc, "//analysis/date/year"));
    }

    @Test
    @DisplayName("molecule links to analysis and database-entry via analysis-ids/database-ids")
    void moleculeLinksAnalysisAndDatabaseEntry() throws Exception {
        Document doc = parse(exporter.export(threeResidueStructure()));
        org.w3c.dom.Element molecule = (org.w3c.dom.Element) doc.getElementsByTagName("molecule").item(0);
        assertEquals("an1", molecule.getAttribute("analysis-ids"));
        assertEquals("db1", molecule.getAttribute("database-ids"));
    }

    @Test
    @DisplayName("no PDB id reported -> no database-entry, and molecule has no database-ids attribute")
    void noDatabaseEntryWhenPdbIdAbsent() throws Exception {
        ExtendedRNASecondaryStructure structure = new ExtendedRNASecondaryStructure.Builder()
            .setSequence("GC")
            .addPair(new Pair(0, 1, "G", "C", BondType.LEONTIS_WESTHOF_cWW))
            .build();
        EnrichedRNASecondaryStructure enriched = RnaModelEnricher.enrich(structure, ToolType.MCANNOTATE, "2026-01-01T00:00:00Z");

        Document doc = parse(exporter.export(enriched));
        assertEquals(0, doc.getElementsByTagName("database-entry").getLength());
        org.w3c.dom.Element molecule = (org.w3c.dom.Element) doc.getElementsByTagName("molecule").item(0);
        assertFalse(molecule.hasAttribute("database-ids"));
        assertTrue(molecule.hasAttribute("analysis-ids"), "analysis is always present, so analysis-ids must always be set");
    }

    @Test
    @DisplayName("non-standard residueName (\"GTP\") gets a <modification>, and seq-data falls back to the standard letter or N")
    void modificationAndSeqDataFallback() throws Exception {
        Document doc = parse(exporter.export(threeResidueStructure()));

        // No reported sequence (set to ""): seq-data falls back to residueName per position:
        // G (standard), C (standard), N (GTP is not standard).
        assertEquals("GCN", text(doc, "//seq-data"));

        assertEquals(1, doc.getElementsByTagName("modification").getLength());
        Node modification = doc.getElementsByTagName("modification").item(0);
        assertEquals("3", text(doc, "base-id/position", modification));
        assertEquals("GTP", text(doc, "modified-type", modification));
    }

    @Test
    @DisplayName("a position referenced by no interaction gets its ordinal in numbering-table and 'N' in seq-data")
    void gapPositionGetsItsOrdinalAndN() throws Exception {
        ResidueId a = new ResidueId.Builder().setAuthAsymId("A").setAuthSeqId(1).setResidueName("G").build();
        ResidueId b = new ResidueId.Builder().setAuthAsymId("A").setAuthSeqId(2).setResidueName("C").build();
        // Positions 0,1 (1-based 1,2) are paired; position 2 (1-based 3) is skipped entirely;
        // positions 3,4 (1-based 4,5) are paired, so length = 5 with a gap at position 3.
        ResidueId d = new ResidueId.Builder().setAuthAsymId("A").setAuthSeqId(4).setResidueName("A").build();
        ResidueId e = new ResidueId.Builder().setAuthAsymId("A").setAuthSeqId(5).setResidueName("U").build();

        Pair ab = new Pair.Builder().setPos1(0).setPos2(1).setType(BondType.LEONTIS_WESTHOF_cWW).setResidue1(a).setResidue2(b).build();
        Pair de = new Pair.Builder().setPos1(3).setPos2(4).setType(BondType.LEONTIS_WESTHOF_cWW).setResidue1(d).setResidue2(e).build();

        ExtendedRNASecondaryStructure structure = new ExtendedRNASecondaryStructure.Builder()
            .setSequence("")
            .addPair(ab)
            .addPair(de)
            .build();
        EnrichedRNASecondaryStructure enriched = RnaModelEnricher.enrich(structure, ToolType.BARNABA, "2026-01-01T00:00:00Z");

        Document doc = parse(exporter.export(enriched));
        // the table holds the positions 1..5 (alternative 3), also for the gap at 3; it used to hold the
        // author numbers with "?" for the gap ("1 2 ? 4 5")
        assertEquals("1 2 3 4 5", text(doc, "//numbering-table").trim().replaceAll("\\s+", " "));
        assertEquals("GCNAU", text(doc, "//seq-data"));
        assertEquals("5", ((org.w3c.dom.Element) doc.getElementsByTagName("numbering-table").item(0)).getAttribute("length"));
    }

    @Test
    @DisplayName("a residue with a null authSeqId does not change numbering-table (1..N, no '?'), and the string 'null' is never written")
    void nullAuthSeqIdDoesNotAppearInNumberingTable() throws Exception {
        // Built by hand: RnaModelEnricher always fills authSeqId (fallback pos + 1), so it can
        // never produce this input.
        ResidueId a = new ResidueId.Builder().setAuthAsymId("A").setResidueName("G").build();
        ResidueId b = new ResidueId.Builder().setAuthAsymId("A").setAuthSeqId(2).setResidueName("C").build();
        assertNull(a.getAuthSeqId());

        AnalysisProvenance provenance = new AnalysisProvenance.Builder()
            .setToolName("test-tool")
            .setExecutionDate("2026-01-01T00:00:00Z")
            .build();
        BasePairInteraction bp = new BasePairInteraction.Builder()
            .setProvenance(provenance)
            .setFirstResidue(a)
            .setSecondResidue(b)
            .setNormalizedFamily(BondType.LEONTIS_WESTHOF_cWW)
            .setCisTransOrientation("cis")
            .build();
        EnrichedRNASecondaryStructure enriched = new EnrichedRNASecondaryStructure.Builder()
            .setSource(new ExtendedRNASecondaryStructure.Builder().setSequence("GC").build())
            .setBasePairInteractions(List.of(bp))
            .setResidueByPosition(Map.of(0, a, 1, b))
            .setProvenance(provenance)
            .build();

        String xml = exporter.export(enriched);
        Document doc = parse(xml);
        // The author number is not in the table any more, so a missing one changes nothing: "1 2"
        // (it used to be "? 2")
        String table = text(doc, "//numbering-table").trim().replaceAll("\\s+", " ");
        assertEquals("1 2", table);
        assertFalse(table.contains("?"), "no '?' in the numbering-table");
        assertEquals("2", ((org.w3c.dom.Element) doc.getElementsByTagName("numbering-table").item(0)).getAttribute("length"));
        assertFalse(xml.contains("null"), "the string 'null' must never be written");
    }

    private String text(Document doc, String relativeXpath, Node context) throws Exception {
        XPath xp = XPathFactory.newInstance().newXPath();
        return (String) xp.evaluate(relativeXpath, context, XPathConstants.STRING);
    }

    private NodeList nodes(Document doc, String relativeXpath, Node context) throws Exception {
        XPath xp = XPathFactory.newInstance().newXPath();
        return (NodeList) xp.evaluate(relativeXpath, context, XPathConstants.NODESET);
    }

    // -------------------------------------------------------------------------
    // One numbering-system, with the positions 1..N (alternative 3)
    // -------------------------------------------------------------------------

    private static String expectedTable(int length) {
        StringBuilder sb = new StringBuilder();
        for (int i = 1; i <= length; i++) {
            if (i > 1) sb.append(' ');
            sb.append(i);
        }
        return sb.toString();
    }

    private static String normalised(String tableText) {
        return tableText.trim().replaceAll("\\s+", " ");
    }

    @Test
    @DisplayName("exactly one numbering-system (num1, used-in-file true) and no numbering-range")
    void oneNumberingSystemAndNoRange() throws Exception {
        Document doc = parse(exporter.export(threeResidueStructure()));

        assertEquals(1, doc.getElementsByTagName("numbering-system").getLength());
        org.w3c.dom.Element system = (org.w3c.dom.Element) doc.getElementsByTagName("numbering-system").item(0);
        assertEquals("num1", system.getAttribute("id"));
        // the base-id of the document use exactly this numbering
        assertEquals("true", system.getAttribute("used-in-file"));
        assertEquals(0, doc.getElementsByTagName("numbering-range").getLength());
        assertEquals(1, doc.getElementsByTagName("numbering-table").getLength());
        assertEquals(1, nodes(doc, "//numbering-system/numbering-table").getLength());
        // the table has the three positions of the structure (length 3 = A, B, C)
        assertEquals("3", ((org.w3c.dom.Element) doc.getElementsByTagName("numbering-table").item(0)).getAttribute("length"));
        assertEquals("1 2 3", normalised(text(doc, "//numbering-table")));
    }

    /** A real output for each of the seven tools: tool and file under src/test/resources. */
    private static final String[][] REAL_FILES = {
        { "BARNABA", "rna-output/barnaba/1YMO_A.pdb.ANNOTATE.pairing.out" },
        { "BPNET", "rna-output/bpnet/1YMO_A.1YMO_A.out" },
        { "FR3D", "rna-output/fr3d/1YMO_A_A_basepair.json" },
        { "MCANNOTATE", "rna-output/mc-annotate/txt/1YMO_A.txt" },
        { "RNAPOLIS", "rna-output/rnapolis/1YMO_A.3db" },
        { "RNAVIEW", "rna-output/rnaview/1YMO_A.pdb.out" },
        { "X3DNA", "rna-output/x3dna-dssr/1YMO_A_dssr.json" },
    };

    @Test
    @DisplayName("for each of the seven tools the numbering-table is 1..N, N = length of seq-data, with no '?'")
    void numberingTableIsOneToNForEveryTool() throws Exception {
        for (String[] entry : REAL_FILES) {
            ToolType tool = ToolType.valueOf(entry[0]);
            ExtendedRNASecondaryStructure structure;
            try (java.io.InputStream is = getClass().getClassLoader().getResourceAsStream(entry[1])) {
                assertNotNull(is, "Resource not found: " + entry[1]);
                structure = it.unicam.cs.bdslab.rna2dunifier.parser.ParserFactory.getParser(tool).parse(is);
            }
            Document doc = parse(exporter.export(RnaModelEnricher.enrich(structure, tool, "2026-01-01T00:00:00Z")));

            int seqLength = text(doc, "//seq-data").length();
            assertTrue(seqLength > 0, entry[0]);
            org.w3c.dom.Element table = (org.w3c.dom.Element) doc.getElementsByTagName("numbering-table").item(0);
            assertEquals(String.valueOf(seqLength), table.getAttribute("length"), entry[0]);
            // the expected string is generated here, not read back from the exporter
            assertEquals(expectedTable(seqLength), normalised(text(doc, "//numbering-table")), entry[0]);
            assertFalse(text(doc, "//numbering-table").contains("?"), entry[0] + ": no '?' in the table");
            assertEquals(1, doc.getElementsByTagName("numbering-system").getLength(), entry[0]);
            assertEquals(0, doc.getElementsByTagName("numbering-range").getLength(), entry[0]);
        }
    }

    @Test
    @DisplayName("with a reference the table is 1..76 and seq-data has 76 letters, with no base-id at the unmodelled 56-58; without it 1..73")
    void numberingTableWithAndWithoutReference() throws Exception {
        it.unicam.cs.bdslab.rna2dunifier.RnaUnifier unifier = new it.unicam.cs.bdslab.rna2dunifier.RnaUnifier();
        java.io.File tool = resourceFile("rna-output/bpnet/4PLX_B.4PLX_B.out");
        java.io.File reference = resourceFile("mmcif/4PLX.cif");

        // With the reference of 4PLX chain B: 76 positions (script on the downloaded 4PLX.cif: _entity_poly_seq has 76
        // rows for entity 1), of which 56, 57 and 58 have no coordinates.
        String withReference = unifier.processLocal(
            tool,
            ToolType.BPNET,
            it.unicam.cs.bdslab.rna2dunifier.OutputFormat.RNAML,
            reference,
            "B"
        );
        Document doc = parse(withReference);
        assertEquals("76", ((org.w3c.dom.Element) doc.getElementsByTagName("numbering-table").item(0)).getAttribute("length"));
        assertEquals(expectedTable(76), normalised(text(doc, "//numbering-table")));
        assertEquals(76, text(doc, "//seq-data").length());
        assertEquals(1, doc.getElementsByTagName("numbering-system").getLength());
        assertFalse(text(doc, "//numbering-table").contains("?"));
        NodeList positions = nodes(doc, "//base-id/position");
        assertTrue(positions.getLength() > 0);
        for (int i = 0; i < positions.getLength(); i++) {
            int position = Integer.parseInt(positions.item(i).getTextContent().trim());
            assertTrue(position >= 1 && position <= 76, "position " + position);
            assertFalse(position >= 56 && position <= 58, "base-id at the unmodelled position " + position);
        }

        // Without a reference: the 73 residues of the bpnet file (raw file: the residue lines have the serial
        // numbers 1..73), numbered by their ordinal.
        String withoutReference = unifier.process(
            tool,
            ToolType.BPNET,
            it.unicam.cs.bdslab.rna2dunifier.OutputFormat.RNAML
        );
        Document plain = parse(withoutReference);
        assertEquals("73", ((org.w3c.dom.Element) plain.getElementsByTagName("numbering-table").item(0)).getAttribute("length"));
        assertEquals(expectedTable(73), normalised(text(plain, "//numbering-table")));
        assertEquals(73, text(plain, "//seq-data").length());
    }

    @Test
    @DisplayName("a pair of unknown family has a bond-orientation when the tool reports it, and only the edges that are known")
    void unknownFamilyKeepsTheReportedOrientation() throws Exception {
        ExtendedRNASecondaryStructure structure = new ExtendedRNASecondaryStructure.Builder()
            .setSequence("GCA")
            .addPair(new Pair.Builder().setPos1(0).setPos2(1).setType(BondType.UNKNOWN).setCisTransOrientation("trans").setSecondEdge("W").build())
            .addPair(new Pair.Builder().setPos1(0).setPos2(2).setType(BondType.UNKNOWN).setFirstEdge("H").build())
            .build();

        Document doc = parse(exporter.export(RnaModelEnricher.enrich(structure, ToolType.X3DNA, "2026-01-01T00:00:00Z")));

        assertEquals(2, nodes(doc, "//base-pair").getLength());
        assertEquals("t", text(doc, "//base-pair[1]/bond-orientation"));
        assertEquals("W", text(doc, "//base-pair[1]/edge-3p"));
        assertEquals(0, nodes(doc, "//base-pair[1]/edge-5p").getLength());
        assertEquals("H", text(doc, "//base-pair[2]/edge-5p"));
        assertEquals(0, nodes(doc, "//base-pair[2]/bond-orientation").getLength(), "not reported: not written");
    }

    @Test
    @DisplayName("the document stays well-formed and keeps its DOCTYPE")
    void documentKeepsDoctypeAndIsWellFormed() throws Exception {
        String xml = exporter.export(threeResidueStructure());
        assertTrue(xml.contains("<!DOCTYPE rnaml SYSTEM \"rnaml.dtd\">"));
        assertNotNull(parse(xml));
    }

    private java.io.File resourceFile(String path) throws Exception {
        java.net.URL url = getClass().getClassLoader().getResource(path);
        assertNotNull(url, "Resource not found: " + path);
        return new java.io.File(url.toURI());
    }
}
