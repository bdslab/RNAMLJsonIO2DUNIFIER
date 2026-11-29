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

package it.unicam.cs.bdslab.rna2dunifier;

import it.unicam.cs.bdslab.rna2dunifier.enrichment.RnaModelEnricher;
import it.unicam.cs.bdslab.rna2dunifier.exporter.BpseqExporter;
import it.unicam.cs.bdslab.rna2dunifier.exporter.JsonExporter;
import it.unicam.cs.bdslab.rna2dunifier.exporter.RnamlExporter;
import it.unicam.cs.bdslab.rna2dunifier.models.ExtendedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.parser.ParserFactory;
import it.unicam.cs.bdslab.rna2dunifier.parser.RnaStructureParser;
import it.unicam.cs.bdslab.rna2dunifier.parser.ToolType;
import java.io.*;
import java.nio.file.Files;
import java.text.ParseException;
import java.util.Objects;

/**
 * Main entry point for the RNA secondary structure unification pipeline.
 *
 * <p>This class provides methods to parse an RNA structure file produced
 * by any of the supported tools (FR3D, RNAview, RNApolis, mc‑annotate, Barnaba,
 * bpnet, x3dna) and convert it into a unified output, in the format chosen with an
 * {@link OutputFormat}:
 * <ul>
 *   <li>{@link OutputFormat#BPSEQ}: canonical bpseq, one row per position with the partner of
 *       the canonical (cWW) pair, or 0 if unpaired ({@link BpseqExporter#printCanonicalBPSEQ})</li>
 *   <li>{@link OutputFormat#BPSEQE}: extended bpseq, which augments the standard bpseq with
 *       additional columns listing the pairing partners for each Leontis‑Westhof bond type at
 *       every position ({@link BpseqExporter#printExtendedBPSEQ})</li>
 *   <li>{@link OutputFormat#JSON}: a JSON document following the current export schema
 *       ({@link JsonExporter#export})</li>
 *   <li>{@link OutputFormat#RNAML}: an RNAML document ({@link RnamlExporter#export})</li>
 * </ul>
 *
 * <p>The unification process consists of:
 * <ol>
 *   <li>Selecting the appropriate parser based on the tool type (or auto‑detecting it)</li>
 *   <li>Parsing the input into an {@link ExtendedRNASecondaryStructure}</li>
 *   <li>Exporting the structure in the requested {@link OutputFormat}; for JSON and RNAML the
 *       structure is first enriched with {@link RnaModelEnricher#enrich(ExtendedRNASecondaryStructure, ToolType)},
 *       which records the execution time at call time</li>
 * </ol>
 *
 * @author Francesco Palozzi
 * @see OutputFormat
 * @see ToolType
 * @see RnaStructureParser
 * @see BpseqExporter
 * @see JsonExporter
 * @see RnamlExporter
 */
public class RnaUnifier {

    private final BpseqExporter exporter;
    private final JsonExporter jsonExporter;
    private final RnamlExporter rnamlExporter;

    public RnaUnifier() {
        this(new BpseqExporter());
    }

    public RnaUnifier(BpseqExporter exporter) {
        this.exporter = exporter;
        this.jsonExporter = new JsonExporter();
        this.rnamlExporter = new RnamlExporter();
    }

    /**
     * Parses an input file and returns its unified representation in the requested format.
     *
     * @param inputFile the input file containing the RNA structure description
     * @param toolType  the tool that generated the input file (determines the parser)
     * @param format    the output format ({@link OutputFormat#BPSEQ}, {@link OutputFormat#BPSEQE},
     *                  {@link OutputFormat#RNAML} or {@link OutputFormat#JSON})
     * @return the string representation of the RNA secondary structure in the requested format
     * @throws NullPointerException if {@code format} is {@code null} (thrown before the file is read)
     * @throws IOException          if an I/O error occurs while reading the file
     * @throws ParseException       if the input file does not conform to the expected format
     */
    public String process(File inputFile, ToolType toolType, OutputFormat format) throws IOException, ParseException {
        Objects.requireNonNull(format, "format");
        try (InputStream is = new FileInputStream(inputFile)) {
            return process(is, toolType, format);
        }
    }

    /**
     * Parses an input file, auto-detecting the source tool, and returns
     * its unified representation in the requested format.
     *
     * @param inputFile the input file to process
     * @param format    the output format ({@link OutputFormat#BPSEQ}, {@link OutputFormat#BPSEQE},
     *                  {@link OutputFormat#RNAML} or {@link OutputFormat#JSON})
     * @return the string representation of the RNA secondary structure in the requested format
     * @throws NullPointerException     if {@code format} is {@code null} (thrown before the file is read)
     * @throws IOException              if an I/O error occurs
     * @throws ParseException           if the format is not valid
     * @throws IllegalArgumentException if the tool type cannot be detected
     */
    public String process(File inputFile, OutputFormat format) throws IOException, ParseException {
        Objects.requireNonNull(format, "format");
        try (BufferedInputStream bis = new BufferedInputStream(new FileInputStream(inputFile))) {
            return process(bis, ParserFactory.detectTool(bis), format);
        }
    }

    /**
     * Parses an input stream and returns its unified representation in the requested format.
     *
     * @param inputStream the input stream containing the RNA structure description
     * @param toolType    the tool that generated the input (determines the parser)
     * @param format      the output format ({@link OutputFormat#BPSEQ}, {@link OutputFormat#BPSEQE},
     *                    {@link OutputFormat#RNAML} or {@link OutputFormat#JSON})
     * @return the string representation of the RNA secondary structure in the requested format
     * @throws NullPointerException if {@code format} is {@code null} (thrown before the stream is read)
     * @throws IOException          if an I/O error occurs while reading the stream
     * @throws ParseException       if the input does not conform to the expected format
     */
    public String process(InputStream inputStream, ToolType toolType, OutputFormat format)
        throws IOException, ParseException {
        Objects.requireNonNull(format, "format");
        RnaStructureParser parser = ParserFactory.getParser(toolType);
        ExtendedRNASecondaryStructure structure = parser.parse(inputStream);
        return switch (format) {
            case BPSEQ -> this.exporter.printCanonicalBPSEQ(structure);
            case BPSEQE -> this.exporter.printExtendedBPSEQ(structure);
            case JSON -> this.jsonExporter.export(RnaModelEnricher.enrich(structure, toolType));
            case RNAML -> this.rnamlExporter.export(RnaModelEnricher.enrich(structure, toolType));
        };
    }

    /**
     * Parses an input stream, auto-detecting the source tool, and returns
     * its unified representation in the requested format.
     *
     * <p>The stream <b>must</b> support mark/reset — wrap in a
     * {@link java.io.BufferedInputStream} if it does not.
     *
     * @param inputStream the stream to process (must support mark/reset)
     * @param format      the output format ({@link OutputFormat#BPSEQ}, {@link OutputFormat#BPSEQE},
     *                    {@link OutputFormat#RNAML} or {@link OutputFormat#JSON})
     * @return the string representation of the RNA secondary structure in the requested format
     * @throws NullPointerException     if {@code format} is {@code null} (thrown before the stream is read)
     * @throws IOException              if an I/O error occurs
     * @throws ParseException           if the format is not valid
     * @throws IllegalArgumentException if the tool type cannot be detected
     */
    public String process(InputStream inputStream, OutputFormat format) throws IOException, ParseException {
        Objects.requireNonNull(format, "format");
        BufferedInputStream bis = new BufferedInputStream(inputStream);
        ToolType type = ParserFactory.detectTool(bis);
        return process(bis, type, format);
    }

    /**
     * Parses an input file and writes its unified representation, in the requested format,
     * directly to an output file.
     *
     * @param inputFile  the input file containing the RNA structure description
     * @param toolType   the tool that generated the input file (determines the parser)
     * @param outputFile the file where the output will be written
     * @param format     the output format ({@link OutputFormat#BPSEQ}, {@link OutputFormat#BPSEQE},
     *                   {@link OutputFormat#RNAML} or {@link OutputFormat#JSON})
     * @throws NullPointerException if {@code format} is {@code null} (thrown before the file is read)
     * @throws IOException          if an I/O error occurs while reading the input or writing the output
     * @throws ParseException       if the input file does not conform to the expected format
     */
    public void processToFile(File inputFile, ToolType toolType, File outputFile, OutputFormat format)
        throws IOException, ParseException {
        String output = process(inputFile, toolType, format);
        Files.write(outputFile.toPath(), output.getBytes());
    }

    /**
     * Parses an input file, auto-detecting the source tool, and writes
     * its unified representation, in the requested format, to the specified file.
     *
     * @param inputFile  the input file to process (tool type will be auto-detected)
     * @param outputFile the file where the output will be written
     * @param format     the output format ({@link OutputFormat#BPSEQ}, {@link OutputFormat#BPSEQE},
     *                   {@link OutputFormat#RNAML} or {@link OutputFormat#JSON})
     * @throws NullPointerException     if {@code format} is {@code null} (thrown before the file is read)
     * @throws IOException              if an I/O error occurs
     * @throws ParseException           if the input format is not valid
     * @throws IllegalArgumentException if the tool type cannot be detected
     */
    public void processToFile(File inputFile, File outputFile, OutputFormat format)
        throws IOException, ParseException {
        String output = process(inputFile, format);
        Files.write(outputFile.toPath(), output.getBytes());
    }
}
