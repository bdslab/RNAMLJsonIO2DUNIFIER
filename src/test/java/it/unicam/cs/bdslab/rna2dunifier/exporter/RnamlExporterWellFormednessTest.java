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
import java.io.ByteArrayInputStream;
import java.io.InputStream;
import java.io.StringReader;
import java.nio.charset.StandardCharsets;
import java.util.List;
import javax.xml.parsers.DocumentBuilder;
import javax.xml.parsers.DocumentBuilderFactory;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.MethodSource;
import org.xml.sax.InputSource;

/**
 * Checks that {@link RnamlExporter} produces well-formed XML for every one of the 54 real
 * sample files used throughout the design doc for all 7 supported tools — the same list, for
 * the same reasons, as {@code JsonExporterSchemaValidationTest} (see its Javadoc for the exact
 * Barnaba/x3dna-DSSR/RNAview sample-counting rules).
 *
 * <p>Unlike the JSON export, there is no schema to validate against here: the DTD is
 * transcribed in the design doc but we have no DTD-validating parser configured in this
 * project, so this test is deliberately limited to well-formedness (every sample must parse as
 * valid XML) — the real DTD constraints (element order, cardinality, {@code #REQUIRED}
 * attributes) are satisfied by construction in {@code RnamlExporter} and exercised by the
 * targeted checks in {@code RnamlExporterTest} instead.
 */
@DisplayName("RnamlExporter output is well-formed XML (54 real sample files)")
class RnamlExporterWellFormednessTest {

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
}
