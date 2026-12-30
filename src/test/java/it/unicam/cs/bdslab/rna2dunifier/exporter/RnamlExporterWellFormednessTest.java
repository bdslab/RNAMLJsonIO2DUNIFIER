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
import it.unicam.cs.bdslab.rna2dunifier.models.EnrichedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.ExtendedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.parser.ParserFactory;
import it.unicam.cs.bdslab.rna2dunifier.parser.RnaStructureParser;
import it.unicam.cs.bdslab.rna2dunifier.parser.ToolType;
import it.unicam.cs.bdslab.rna2dunifier.reference.ChainReference;
import it.unicam.cs.bdslab.rna2dunifier.reference.ChainReferenceReader;
import it.unicam.cs.bdslab.rna2dunifier.reference.ReferenceReindexer;
import java.io.ByteArrayInputStream;
import java.io.File;
import java.io.InputStream;
import java.io.StringReader;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import javax.xml.parsers.DocumentBuilder;
import javax.xml.parsers.DocumentBuilderFactory;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.MethodSource;
import org.junit.jupiter.params.provider.ValueSource;
import org.xml.sax.ErrorHandler;
import org.xml.sax.InputSource;
import org.xml.sax.SAXException;
import org.xml.sax.SAXParseException;

/**
 * Checks that {@link RnamlExporter} produces well-formed XML that is valid against the RNAML DTD, for every one of
 * the 54 real sample files used throughout the design doc for all 7 supported tools — the same list, for
 * the same reasons, as {@code JsonExporterSchemaValidationTest} (see its Javadoc for the exact
 * Barnaba/x3dna-DSSR/RNAview sample-counting rules) — and for documents aligned to a reference.
 *
 * <p>The DTD is {@code docs/design/rnaml-export/rnaml.dtd}, loaded straight from docs/: it is part of the
 * documentation and is not packaged in the jar. The documents are read by a validating JAXP parser that resolves the
 * {@code rnaml.dtd} of their DOCTYPE to that file and refuses any other external entity, so nothing is read from the
 * network. A validity error (element order, cardinality, {@code #REQUIRED} attributes, ID/IDREF links, undeclared
 * names) is a failure, like an error of well-formedness.
 *
 * <p>The DTD declares the content of the leaves only as text, so the vocabulary of the values (for example
 * {@code c}/{@code t} for {@code bond-orientation}) is checked by {@code RnamlExporterTest} instead.
 */
@DisplayName("RnamlExporter output is well-formed XML, valid against the RNAML DTD")
class RnamlExporterWellFormednessTest {

    private static final Path DTD = Path.of("docs/design/rnaml-export/rnaml.dtd");
    private static final Path EXAMPLES = Path.of("docs/design/rnaml-export/examples");
    private static final String DATE = "2026-09-19T00:00:00Z";
    private static final String REF_4PLX = "mmcif/4PLX.cif";

    record Sample(ToolType type, String path) {
        @Override
        public String toString() {
            return type + ": " + path;
        }
    }

    static List<Sample> samples() {
        return JsonExporterSchemaValidationTest.samples()
            .stream()
            .map(s -> new Sample(s.type(), s.path()))
            .toList();
    }

    @Test
    @DisplayName("the sample list covers exactly the 54 files the design doc validated")
    void sampleListHasExactlyFiftyFourEntries() {
        assertEquals(54, samples().size());
    }

    @ParameterizedTest(name = "{0}")
    @MethodSource("samples")
    @DisplayName("exports well-formed XML")
    void everySampleExportsWellFormedXml(Sample sample) throws Exception {
        RnaStructureParser parser = ParserFactory.getParser(sample.type());
        ExtendedRNASecondaryStructure structure;
        try (InputStream is = resource(sample.path())) {
            structure = parser.parse(is);
        }
        EnrichedRNASecondaryStructure enriched = RnaModelEnricher.enrich(structure, sample.type(), "2026-09-19T00:00:00Z");
        String xml = new RnamlExporter().export(enriched);

        DocumentBuilderFactory factory = DocumentBuilderFactory.newInstance();
        factory.setFeature("http://apache.org/xml/features/nonvalidating/load-external-dtd", false);
        DocumentBuilder builder = factory.newDocumentBuilder();
        builder.setEntityResolver((publicId, systemId) -> new InputSource(new StringReader("")));

        assertDoesNotThrow(
            () -> builder.parse(new ByteArrayInputStream(xml.getBytes(StandardCharsets.UTF_8))),
            () -> sample + " produced malformed XML:\n" + xml
        );
    }

    private InputStream resource(String path) {
        InputStream is = getClass().getClassLoader().getResourceAsStream(path);
        assertNotNull(is, "Resource not found: " + path);
        return is;
    }

    // -------------------------------------------------------------------------
    // Validation against the DTD
    // -------------------------------------------------------------------------

    /** Every validity error stops the parsing: the default handler of JAXP only prints them. */
    private static final ErrorHandler FAIL_ON_ERROR = new ErrorHandler() {
        @Override
        public void warning(SAXParseException exception) throws SAXException {
            throw exception;
        }

        @Override
        public void error(SAXParseException exception) throws SAXException {
            throw exception;
        }

        @Override
        public void fatalError(SAXParseException exception) throws SAXException {
            throw exception;
        }
    };

    /** Parses the document with a validating parser; a {@link SAXParseException} tells why it is not valid. */
    private static void validate(String xml) throws Exception {
        DocumentBuilderFactory factory = DocumentBuilderFactory.newInstance();
        factory.setValidating(true);
        DocumentBuilder builder = factory.newDocumentBuilder();
        builder.setEntityResolver((publicId, systemId) -> {
            if (systemId == null || !systemId.endsWith("/rnaml.dtd")) {
                throw new SAXException("unexpected external entity: " + systemId);
            }
            return new InputSource(new StringReader(Files.readString(DTD)));
        });
        builder.setErrorHandler(FAIL_ON_ERROR);
        builder.parse(new InputSource(new StringReader(xml)));
    }

    private static void assertValid(String xml, String description) {
        assertDoesNotThrow(() -> validate(xml), () -> description + " is not valid against the DTD:\n" + xml);
    }

    private ExtendedRNASecondaryStructure parse(ToolType type, String path) throws Exception {
        try (InputStream is = resource(path)) {
            return ParserFactory.getParser(type).parse(is);
        }
    }

    /** The RNAML of a structure aligned to a chain of a local reference file. */
    private String exportWithReference(ExtendedRNASecondaryStructure structure, ToolType type, String referencePath, String chain)
        throws Exception {
        File referenceFile = new File(getClass().getClassLoader().getResource(referencePath).toURI());
        ChainReference reference = ChainReferenceReader.read(referenceFile, chain);
        ExtendedRNASecondaryStructure aligned = ReferenceReindexer.reindex(structure, type, reference);
        return new RnamlExporter().export(RnaModelEnricher.enrich(aligned, type, reference, DATE));
    }

    @ParameterizedTest(name = "{0}")
    @MethodSource("samples")
    @DisplayName("without a reference, every sample gives a document valid against the DTD")
    void everySampleIsValidAgainstTheDtd(Sample sample) throws Exception {
        ExtendedRNASecondaryStructure structure = parse(sample.type(), sample.path());
        assertValid(new RnamlExporter().export(RnaModelEnricher.enrich(structure, sample.type(), DATE)), sample.toString());
    }

    record ReferenceSample(ToolType type, String path, String referencePath, String chain) {
        @Override
        public String toString() {
            return type + ": " + path + " with " + referencePath + ", chain " + chain;
        }
    }

    /** One sample per tool; there is no RNAview output for 4PLX, chain B, so RNAview uses 4V9D, chain AV. */
    static List<ReferenceSample> samplesWithReference() {
        return List.of(
            new ReferenceSample(ToolType.BARNABA, "rna-output/barnaba/4PLX_B.pdb.ANNOTATE.pairing.out", REF_4PLX, "B"),
            new ReferenceSample(ToolType.BPNET, "rna-output/bpnet/4PLX_B.4PLX_B.out", REF_4PLX, "B"),
            new ReferenceSample(ToolType.FR3D, "rna-output/fr3d/4PLX_B_B_basepair.json", REF_4PLX, "B"),
            new ReferenceSample(ToolType.MCANNOTATE, "rna-output/mc-annotate/txt/4PLX_B.txt", REF_4PLX, "B"),
            new ReferenceSample(ToolType.RNAPOLIS, "rna-output/rnapolis/4PLX_B.3db", REF_4PLX, "B"),
            new ReferenceSample(ToolType.X3DNA, "rna-output/x3dna-dssr/4PLX_B_dssr.json", REF_4PLX, "B"),
            new ReferenceSample(ToolType.RNAVIEW, "rna-output/rnaview/4V9D_AV_1.pdb.out", "mmcif/4V9D_chain_AV_C1prime.cif", "AV")
        );
    }

    @ParameterizedTest(name = "{0}")
    @MethodSource("samplesWithReference")
    @DisplayName("with an mmCIF reference, the document of every tool is valid against the DTD")
    void documentsWithAReferenceAreValidAgainstTheDtd(ReferenceSample sample) throws Exception {
        String xml = exportWithReference(parse(sample.type(), sample.path()), sample.type(), sample.referencePath(), sample.chain());
        assertTrue(xml.contains("<base-pair>"), sample + " must keep some base pairs");
        assertValid(xml, sample.toString());
    }

    @Test
    @DisplayName("with a PDB reference, the document is valid against the DTD")
    void documentWithAPdbReferenceIsValidAgainstTheDtd() throws Exception {
        ExtendedRNASecondaryStructure structure = parse(ToolType.BPNET, "rna-output/bpnet/4PLX_B.4PLX_B.out");
        String xml = exportWithReference(structure, ToolType.BPNET, "mmcif/4PLX_chain_B.pdb", "B");
        assertTrue(xml.contains("<base-pair>"));
        assertValid(xml, "bpnet 4PLX_B with a PDB reference");
    }

    @Test
    @DisplayName("with a reference and zero interactions, the document is valid against the DTD")
    void documentWithAReferenceAndNoInteractionsIsValidAgainstTheDtd() throws Exception {
        ExtendedRNASecondaryStructure empty = new ExtendedRNASecondaryStructure.Builder().build();
        String xml = exportWithReference(empty, ToolType.BPNET, REF_4PLX, "B");
        assertFalse(xml.contains("<base-pair>"));
        assertFalse(xml.contains("<base-stack>"));
        assertValid(xml, "a structure with zero interactions");
    }

    @Test
    @DisplayName("a pair of unknown family with its orientation and one edge (RNAview 'H/. tran', 2K95) gives a document valid against the DTD")
    void unknownPairWithOrientationIsValidAgainstTheDtd() throws Exception {
        ExtendedRNASecondaryStructure structure = parse(ToolType.RNAVIEW, "rna-output/rnaview/2K95_A.pdb.out");
        String xml = new RnamlExporter().export(RnaModelEnricher.enrich(structure, ToolType.RNAVIEW, DATE));
        // "14_44, A:   106 C-C   180 A: H/. tran": edge-5p and bond-orientation, no edge-3p
        String pair = xml
            .lines()
            .map(String::strip)
            .collect(java.util.stream.Collectors.joining())
            .replaceFirst(".*<base-pair>(?=<base-id-5p><base-id><position>14</position></base-id></base-id-5p><base-id-3p><base-id><position>44<)", "")
            .replaceFirst("</base-pair>.*", "");
        assertTrue(pair.endsWith("</base-id-3p><edge-5p>H</edge-5p><bond-orientation>t</bond-orientation>"), pair);
        assertValid(xml, "RNAview 2K95_A");
    }

    @ParameterizedTest(name = "{0}")
    @ValueSource(strings = { "1YMO_A.mcannotate.example.rnaml.xml", "1YMO_A.x3dna.example.rnaml.xml" })
    @DisplayName("the two examples in docs/design/rnaml-export/examples are valid against the DTD")
    void examplesInDocsAreValidAgainstTheDtd(String name) throws Exception {
        assertValid(Files.readString(EXAMPLES.resolve(name)), name);
    }

    /**
     * A synthetic alteration of a valid document.
     *
     * @param name what is wrong in the altered document
     * @param regex the text to alter, only at its first occurrence
     * @param replacement the altered text
     * @param reported a name that the validity error must report (the rest of the message depends on the locale)
     */
    record Alteration(String name, String regex, String replacement, String reported) {
        @Override
        public String toString() {
            return name;
        }
    }

    static List<Alteration> alterations() {
        return List.of(
            new Alteration(
                "children of base-pair in the wrong order",
                "(?s)(<base-id-5p>.*?</base-id-5p>)(\\s*)(<base-id-3p>.*?</base-id-3p>)",
                "$3$2$1",
                "base-pair"
            ),
            new Alteration("molecule without its id attribute", "(<molecule[^>]*?) id=\"mol1\"", "$1", "molecule"),
            new Alteration("analysis-ids that points to no id", "analysis-ids=\"an1\"", "analysis-ids=\"an99\"", "an99"),
            new Alteration("element that the DTD does not declare", "<edge-5p>W</edge-5p>", "<edge-5p>W</edge-5p><not-declared/>", "not-declared")
        );
    }

    @ParameterizedTest(name = "{0}")
    @MethodSource("alterations")
    @DisplayName("negative checks (synthetic): an altered document, still well-formed, is rejected")
    void alteredDocumentsAreRejected(Alteration alteration) throws Exception {
        ExtendedRNASecondaryStructure structure = parse(ToolType.MCANNOTATE, "rna-output/mc-annotate/txt/1YMO_A.txt");
        String valid = new RnamlExporter().export(RnaModelEnricher.enrich(structure, ToolType.MCANNOTATE, DATE));
        assertValid(valid, "the document to alter");

        String altered = valid.replaceFirst(alteration.regex(), alteration.replacement());
        assertNotEquals(valid, altered, "the alteration must change the document");

        // Still well-formed: what rejects it is the DTD.
        DocumentBuilder nonValidating = DocumentBuilderFactory.newInstance().newDocumentBuilder();
        nonValidating.setEntityResolver((publicId, systemId) -> new InputSource(new StringReader("")));
        assertDoesNotThrow(() -> nonValidating.parse(new InputSource(new StringReader(altered))));

        SAXParseException rejected = assertThrows(SAXParseException.class, () -> validate(altered));
        assertTrue(rejected.getMessage().contains(alteration.reported()), rejected.getMessage());
    }
}
