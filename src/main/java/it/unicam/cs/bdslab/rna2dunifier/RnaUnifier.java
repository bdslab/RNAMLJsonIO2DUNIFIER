/*
 * Copyright 2026 Francesco Palozzi, Leonardo Castignani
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
import it.unicam.cs.bdslab.rna2dunifier.models.EnrichedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.ExtendedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.parser.ParserFactory;
import it.unicam.cs.bdslab.rna2dunifier.parser.RnaStructureParser;
import it.unicam.cs.bdslab.rna2dunifier.parser.ToolType;
import it.unicam.cs.bdslab.rna2dunifier.reference.ChainReference;
import it.unicam.cs.bdslab.rna2dunifier.reference.ChainReferenceReader;
import it.unicam.cs.bdslab.rna2dunifier.reference.CifDownloader;
import it.unicam.cs.bdslab.rna2dunifier.reference.RcsbCifDownloader;
import it.unicam.cs.bdslab.rna2dunifier.reference.ReferenceReindexer;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.text.ParseException;
import java.util.Objects;
import org.slf4j.Logger;
import org.slf4j.LoggerFactory;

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
 * <p>There are two ways to use it.
 * <ul>
 *   <li><strong>Without a reference</strong> ({@code process} and {@code processToFile} with the tool output only):
 *       the positions are those that the tool output gives, as they are.</li>
 *   <li><strong>With a reference</strong> ({@code process}, {@code processToFile}, {@code processLocal},
 *       {@code processToFileLocal}, {@code parse} and {@code parseLocal} with a PDB ID or a local file): the index of
 *       every output format is the position of the residue in the full sequence of the reference chain
 *       ({@code _entity_poly_seq.num}, from 1, with the residues without coordinates included). The reference is an
 *       mmCIF file downloaded from RCSB for a PDB ID ({@code process}, {@code processToFile}, {@code parse}) or a
 *       local mmCIF or PDB file ({@code processLocal}, {@code processToFileLocal}, {@code parseLocal}).
 *       The {@code parse} methods return the {@link EnrichedRNASecondaryStructure} instead of a string, and the
 *       {@code processToFile} and {@code processToFileLocal} methods write the string to a file.</li>
 * </ul>
 *
 * <p>This version handles structures with a single chain: the tool output, with or without a reference, must
 * describe one chain; support for several chains is planned for a future version.
 *
 * <p>With a reference, {@code authChainId} (the author chain
 * identifier, {@code auth_asym_id}) selects the chain <em>of the reference</em>. A residue whose own author chain,
 * for the tools that report it, is not accepted for that chain (it must be equal to it; RNAview writes the chain in
 * upper case, so for RNAview the comparison ignores the case, and it can also write the last part of it) makes its pair
 * be discarded with a warning; so do the pairs with a residue that cannot be found in
 * the reference: it is not in it, has no coordinates, has an ambiguous number or, for RNAview and bpnet, is at a
 * position or has an author number that is not the one of the reference. With RNAview, a chain that is accepted only
 * because it is the last part of the one of the reference is reported with a warning. The letters of the pairs that are
 * kept are then compared with the ones of the reference: if at least 10 residues can be compared and at least 20% of them
 * are different, every method with a reference throws an {@link IllegalArgumentException} (the numbering, the chain or
 * the structure is probably wrong) and no output file is written; fewer different letters are reported with one warning
 * (see {@link ReferenceReindexer}). {@code modelNumber} (1-based, 1 when omitted) selects the model of the reference.
 * Every such method also exists without the {@link ToolType}, which is then detected automatically.
 *
 * <p>The unification process consists of:
 * <ol>
 *   <li>Selecting the appropriate parser based on the tool type (or auto‑detecting it)</li>
 *   <li>Parsing the input into an {@link ExtendedRNASecondaryStructure}</li>
 *   <li>With a reference only: reading the reference ({@link ChainReferenceReader}) and moving the positions onto it
 *       ({@link ReferenceReindexer})</li>
 *   <li>Exporting the structure in the requested {@link OutputFormat}; for JSON and RNAML the
 *       structure is first enriched with {@link RnaModelEnricher#enrich(ExtendedRNASecondaryStructure, ToolType)},
 *       which records the execution time at call time</li>
 * </ol>
 *
 * @author Francesco Palozzi
 * @author Leonardo Castignani
 * @see OutputFormat
 * @see ToolType
 * @see RnaStructureParser
 * @see BpseqExporter
 * @see JsonExporter
 * @see RnamlExporter
 * @see ChainReferenceReader
 * @see ReferenceReindexer
 */
public class RnaUnifier {

    private static final Logger logger = LoggerFactory.getLogger(RnaUnifier.class);

    private final BpseqExporter exporter;
    private final JsonExporter jsonExporter;
    private final RnamlExporter rnamlExporter;
    private final CifDownloader downloader;

    public RnaUnifier() {
        this(new BpseqExporter());
    }

    public RnaUnifier(BpseqExporter exporter) {
        this(exporter, new RcsbCifDownloader());
    }

    /**
     * Creates an instance with the given way to obtain the mmCIF of a PDB ID (used by {@code process},
     * {@code processToFile} and {@code parse} with a PDB ID); a different one is useful in tests, to avoid the network.
     *
     * @param exporter   the BPSEQ exporter
     * @param downloader the downloader of the mmCIF files
     */
    public RnaUnifier(BpseqExporter exporter, CifDownloader downloader) {
        this.exporter = exporter;
        this.jsonExporter = new JsonExporter();
        this.rnamlExporter = new RnamlExporter();
        this.downloader = Objects.requireNonNull(downloader, "downloader");
    }

    /**
     * Parses an input file and returns its unified representation in the requested format.
     *
     * @param inputFile the input file containing the RNA structure description, for a single chain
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
     * @param inputFile the input file to process, for a single chain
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
     * @param inputStream the input stream containing the RNA structure description, for a single chain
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
     * @param inputStream the stream to process, for a single chain (must support mark/reset)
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
     * @param inputFile  the input file containing the RNA structure description, for a single chain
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
        Files.write(outputFile.toPath(), output.getBytes(StandardCharsets.UTF_8));
    }

    /**
     * Parses an input file, auto-detecting the source tool, and writes
     * its unified representation, in the requested format, to the specified file.
     *
     * @param inputFile  the input file to process, for a single chain (tool type will be auto-detected)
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
        Files.write(outputFile.toPath(), output.getBytes(StandardCharsets.UTF_8));
    }

    // ------------------------------------------------------------------ //
    //  process  (reference downloaded from RCSB)
    // ------------------------------------------------------------------ //

    /**
     * Same as {@link #process(File, ToolType, OutputFormat, String, String, int)} but it uses model 1 of the reference.
     *
     * @param toolOutput the output file of the annotation tool, for a single chain
     * @param toolType the tool that generated the output (determines the parser)
     * @param format the output format ({@link OutputFormat#BPSEQ}, {@link OutputFormat#BPSEQE}, {@link OutputFormat#RNAML} or {@link OutputFormat#JSON})
     * @param pdbId the PDB ID of the structure (four characters, such as {@code 4PLX}, or the extended form, such as {@code pdb_00004plx}): its mmCIF file is downloaded from RCSB, used and deleted
     * @param authChainId the author chain identifier ({@code auth_asym_id}) of the chain of the reference to align to (the tool output is for a single chain)
     * @return the structure in the requested format
     * @throws NullPointerException     if an argument is {@code null} (thrown before anything is read or downloaded)
     * @throws IllegalArgumentException if {@code authChainId} is blank, {@code modelNumber} is below 1, the PDB ID is not valid,
     *                                   the chain or the model is not in the reference, the reference type is unknown, the tool
     *                                   cannot be detected, or (RNApolis) the lengths do not match
     * @throws IOException              if the tool output or the reference cannot be read or downloaded
     * @throws ParseException           if the tool output does not conform to the expected format
     */
    public String process(File toolOutput, ToolType toolType, OutputFormat format, String pdbId, String authChainId)
        throws IOException, ParseException {
        return process(toolOutput, toolType, format, pdbId, authChainId, 1);
    }

    /**
     * Parses the output of an annotation tool, downloads the mmCIF file of the structure from RCSB and aligns the
     * positions of the tool to the reference numbering: the position of a residue in the full sequence of the
     * chain of the reference ({@code _entity_poly_seq.num}, from 1, with the residues without coordinates
     * included). The result is the string of the requested format.
     *
     * <p>The output of the tool describes a single chain; {@code authChainId} selects the chain of the reference.
     * A residue whose own author chain, for the tools that report it, is not accepted for {@code authChainId} (it
     * must be equal to it; RNAview writes the chain in upper case, so for RNAview the comparison ignores the case, and
     * it can also write the last part of it) makes its pair be discarded, with a warning;
     * so do the pairs with a residue that cannot be found in the reference: it is not in it, has no coordinates, has an
     * ambiguous number or, for RNAview and bpnet, is at a position or has an author number that is not the one of the
     * reference. The reference is read
     * offline and, when downloaded, its temporary file is always deleted. See {@link ReferenceReindexer}.
     *
     * @param toolOutput the output file of the annotation tool, for a single chain
     * @param toolType the tool that generated the output (determines the parser)
     * @param format the output format ({@link OutputFormat#BPSEQ}, {@link OutputFormat#BPSEQE}, {@link OutputFormat#RNAML} or {@link OutputFormat#JSON})
     * @param pdbId the PDB ID of the structure (four characters, such as {@code 4PLX}, or the extended form, such as {@code pdb_00004plx}): its mmCIF file is downloaded from RCSB, used and deleted
     * @param authChainId the author chain identifier ({@code auth_asym_id}) of the chain of the reference to align to (the tool output is for a single chain)
     * @param modelNumber the 1-based model of the reference (1 when omitted)
     * @return the structure in the requested format
     * @throws NullPointerException     if an argument is {@code null} (thrown before anything is read or downloaded)
     * @throws IllegalArgumentException if {@code authChainId} is blank, {@code modelNumber} is below 1, the PDB ID is not valid,
     *                                   the chain or the model is not in the reference, the reference type is unknown, the tool
     *                                   cannot be detected, or (RNApolis) the lengths do not match
     * @throws IOException              if the tool output or the reference cannot be read or downloaded
     * @throws ParseException           if the tool output does not conform to the expected format
     */
    public String process(File toolOutput, ToolType toolType, OutputFormat format, String pdbId, String authChainId, int modelNumber)
        throws IOException, ParseException {
        Objects.requireNonNull(toolOutput, "toolOutput");
        Objects.requireNonNull(toolType, "toolType");
        Objects.requireNonNull(format, "format");
        Objects.requireNonNull(pdbId, "pdbId");
        Objects.requireNonNull(authChainId, "authChainId");
        Reindexed reindexed = reindexed(new ToolInput(toolOutput, null), toolType, null, pdbId, authChainId, modelNumber);
        return export(reindexed, format);
    }

    /**
     * Same as {@link #process(File, ToolType, OutputFormat, String, String, int)} but it detects the tool automatically, uses model 1 of the reference.
     *
     * @param toolOutput the output file of the annotation tool, for a single chain
     * @param format the output format ({@link OutputFormat#BPSEQ}, {@link OutputFormat#BPSEQE}, {@link OutputFormat#RNAML} or {@link OutputFormat#JSON})
     * @param pdbId the PDB ID of the structure (four characters, such as {@code 4PLX}, or the extended form, such as {@code pdb_00004plx}): its mmCIF file is downloaded from RCSB, used and deleted
     * @param authChainId the author chain identifier ({@code auth_asym_id}) of the chain of the reference to align to (the tool output is for a single chain)
     * @return the structure in the requested format
     * @throws NullPointerException     if an argument is {@code null} (thrown before anything is read or downloaded)
     * @throws IllegalArgumentException if {@code authChainId} is blank, {@code modelNumber} is below 1, the PDB ID is not valid,
     *                                   the chain or the model is not in the reference, the reference type is unknown, the tool
     *                                   cannot be detected, or (RNApolis) the lengths do not match
     * @throws IOException              if the tool output or the reference cannot be read or downloaded
     * @throws ParseException           if the tool output does not conform to the expected format
     */
    public String process(File toolOutput, OutputFormat format, String pdbId, String authChainId)
        throws IOException, ParseException {
        return process(toolOutput, format, pdbId, authChainId, 1);
    }

    /**
     * Same as {@link #process(File, ToolType, OutputFormat, String, String, int)} but it detects the tool automatically.
     *
     * @param toolOutput the output file of the annotation tool, for a single chain
     * @param format the output format ({@link OutputFormat#BPSEQ}, {@link OutputFormat#BPSEQE}, {@link OutputFormat#RNAML} or {@link OutputFormat#JSON})
     * @param pdbId the PDB ID of the structure (four characters, such as {@code 4PLX}, or the extended form, such as {@code pdb_00004plx}): its mmCIF file is downloaded from RCSB, used and deleted
     * @param authChainId the author chain identifier ({@code auth_asym_id}) of the chain of the reference to align to (the tool output is for a single chain)
     * @param modelNumber the 1-based model of the reference (1 when omitted)
     * @return the structure in the requested format
     * @throws NullPointerException     if an argument is {@code null} (thrown before anything is read or downloaded)
     * @throws IllegalArgumentException if {@code authChainId} is blank, {@code modelNumber} is below 1, the PDB ID is not valid,
     *                                   the chain or the model is not in the reference, the reference type is unknown, the tool
     *                                   cannot be detected, or (RNApolis) the lengths do not match
     * @throws IOException              if the tool output or the reference cannot be read or downloaded
     * @throws ParseException           if the tool output does not conform to the expected format
     */
    public String process(File toolOutput, OutputFormat format, String pdbId, String authChainId, int modelNumber)
        throws IOException, ParseException {
        Objects.requireNonNull(toolOutput, "toolOutput");
        Objects.requireNonNull(format, "format");
        Objects.requireNonNull(pdbId, "pdbId");
        Objects.requireNonNull(authChainId, "authChainId");
        Reindexed reindexed = reindexed(new ToolInput(toolOutput, null), null, null, pdbId, authChainId, modelNumber);
        return export(reindexed, format);
    }

    /**
     * Same as {@link #process(File, ToolType, OutputFormat, String, String, int)} but it reads the tool output from a stream, uses model 1 of the reference.
     *
     * @param toolOutput the output of the annotation tool, for a single chain (the stream is not closed)
     * @param toolType the tool that generated the output (determines the parser)
     * @param format the output format ({@link OutputFormat#BPSEQ}, {@link OutputFormat#BPSEQE}, {@link OutputFormat#RNAML} or {@link OutputFormat#JSON})
     * @param pdbId the PDB ID of the structure (four characters, such as {@code 4PLX}, or the extended form, such as {@code pdb_00004plx}): its mmCIF file is downloaded from RCSB, used and deleted
     * @param authChainId the author chain identifier ({@code auth_asym_id}) of the chain of the reference to align to (the tool output is for a single chain)
     * @return the structure in the requested format
     * @throws NullPointerException     if an argument is {@code null} (thrown before anything is read or downloaded)
     * @throws IllegalArgumentException if {@code authChainId} is blank, {@code modelNumber} is below 1, the PDB ID is not valid,
     *                                   the chain or the model is not in the reference, the reference type is unknown, the tool
     *                                   cannot be detected, or (RNApolis) the lengths do not match
     * @throws IOException              if the tool output or the reference cannot be read or downloaded
     * @throws ParseException           if the tool output does not conform to the expected format
     */
    public String process(InputStream toolOutput, ToolType toolType, OutputFormat format, String pdbId, String authChainId)
        throws IOException, ParseException {
        return process(toolOutput, toolType, format, pdbId, authChainId, 1);
    }

    /**
     * Same as {@link #process(File, ToolType, OutputFormat, String, String, int)} but it reads the tool output from a stream.
     *
     * @param toolOutput the output of the annotation tool, for a single chain (the stream is not closed)
     * @param toolType the tool that generated the output (determines the parser)
     * @param format the output format ({@link OutputFormat#BPSEQ}, {@link OutputFormat#BPSEQE}, {@link OutputFormat#RNAML} or {@link OutputFormat#JSON})
     * @param pdbId the PDB ID of the structure (four characters, such as {@code 4PLX}, or the extended form, such as {@code pdb_00004plx}): its mmCIF file is downloaded from RCSB, used and deleted
     * @param authChainId the author chain identifier ({@code auth_asym_id}) of the chain of the reference to align to (the tool output is for a single chain)
     * @param modelNumber the 1-based model of the reference (1 when omitted)
     * @return the structure in the requested format
     * @throws NullPointerException     if an argument is {@code null} (thrown before anything is read or downloaded)
     * @throws IllegalArgumentException if {@code authChainId} is blank, {@code modelNumber} is below 1, the PDB ID is not valid,
     *                                   the chain or the model is not in the reference, the reference type is unknown, the tool
     *                                   cannot be detected, or (RNApolis) the lengths do not match
     * @throws IOException              if the tool output or the reference cannot be read or downloaded
     * @throws ParseException           if the tool output does not conform to the expected format
     */
    public String process(InputStream toolOutput, ToolType toolType, OutputFormat format, String pdbId, String authChainId, int modelNumber)
        throws IOException, ParseException {
        Objects.requireNonNull(toolOutput, "toolOutput");
        Objects.requireNonNull(toolType, "toolType");
        Objects.requireNonNull(format, "format");
        Objects.requireNonNull(pdbId, "pdbId");
        Objects.requireNonNull(authChainId, "authChainId");
        Reindexed reindexed = reindexed(new ToolInput(null, toolOutput), toolType, null, pdbId, authChainId, modelNumber);
        return export(reindexed, format);
    }

    /**
     * Same as {@link #process(File, ToolType, OutputFormat, String, String, int)} but it reads the tool output from a stream, detects the tool automatically (the stream must support mark/reset, or is wrapped), uses model 1 of the reference.
     *
     * @param toolOutput the output of the annotation tool, for a single chain (the stream is not closed)
     * @param format the output format ({@link OutputFormat#BPSEQ}, {@link OutputFormat#BPSEQE}, {@link OutputFormat#RNAML} or {@link OutputFormat#JSON})
     * @param pdbId the PDB ID of the structure (four characters, such as {@code 4PLX}, or the extended form, such as {@code pdb_00004plx}): its mmCIF file is downloaded from RCSB, used and deleted
     * @param authChainId the author chain identifier ({@code auth_asym_id}) of the chain of the reference to align to (the tool output is for a single chain)
     * @return the structure in the requested format
     * @throws NullPointerException     if an argument is {@code null} (thrown before anything is read or downloaded)
     * @throws IllegalArgumentException if {@code authChainId} is blank, {@code modelNumber} is below 1, the PDB ID is not valid,
     *                                   the chain or the model is not in the reference, the reference type is unknown, the tool
     *                                   cannot be detected, or (RNApolis) the lengths do not match
     * @throws IOException              if the tool output or the reference cannot be read or downloaded
     * @throws ParseException           if the tool output does not conform to the expected format
     */
    public String process(InputStream toolOutput, OutputFormat format, String pdbId, String authChainId)
        throws IOException, ParseException {
        return process(toolOutput, format, pdbId, authChainId, 1);
    }

    /**
     * Same as {@link #process(File, ToolType, OutputFormat, String, String, int)} but it reads the tool output from a stream, detects the tool automatically (the stream must support mark/reset, or is wrapped).
     *
     * @param toolOutput the output of the annotation tool, for a single chain (the stream is not closed)
     * @param format the output format ({@link OutputFormat#BPSEQ}, {@link OutputFormat#BPSEQE}, {@link OutputFormat#RNAML} or {@link OutputFormat#JSON})
     * @param pdbId the PDB ID of the structure (four characters, such as {@code 4PLX}, or the extended form, such as {@code pdb_00004plx}): its mmCIF file is downloaded from RCSB, used and deleted
     * @param authChainId the author chain identifier ({@code auth_asym_id}) of the chain of the reference to align to (the tool output is for a single chain)
     * @param modelNumber the 1-based model of the reference (1 when omitted)
     * @return the structure in the requested format
     * @throws NullPointerException     if an argument is {@code null} (thrown before anything is read or downloaded)
     * @throws IllegalArgumentException if {@code authChainId} is blank, {@code modelNumber} is below 1, the PDB ID is not valid,
     *                                   the chain or the model is not in the reference, the reference type is unknown, the tool
     *                                   cannot be detected, or (RNApolis) the lengths do not match
     * @throws IOException              if the tool output or the reference cannot be read or downloaded
     * @throws ParseException           if the tool output does not conform to the expected format
     */
    public String process(InputStream toolOutput, OutputFormat format, String pdbId, String authChainId, int modelNumber)
        throws IOException, ParseException {
        Objects.requireNonNull(toolOutput, "toolOutput");
        Objects.requireNonNull(format, "format");
        Objects.requireNonNull(pdbId, "pdbId");
        Objects.requireNonNull(authChainId, "authChainId");
        Reindexed reindexed = reindexed(new ToolInput(null, toolOutput), null, null, pdbId, authChainId, modelNumber);
        return export(reindexed, format);
    }

    // ------------------------------------------------------------------ //
    //  processToFile  (reference downloaded from RCSB)
    // ------------------------------------------------------------------ //

    /**
     * Same as {@link #processToFile(File, ToolType, File, OutputFormat, String, String, int)} but it uses model 1 of the reference.
     *
     * @param toolOutput the output file of the annotation tool, for a single chain
     * @param toolType the tool that generated the output (determines the parser)
     * @param outputFile the file where the output will be written
     * @param format the output format ({@link OutputFormat#BPSEQ}, {@link OutputFormat#BPSEQE}, {@link OutputFormat#RNAML} or {@link OutputFormat#JSON})
     * @param pdbId the PDB ID of the structure (four characters, such as {@code 4PLX}, or the extended form, such as {@code pdb_00004plx}): its mmCIF file is downloaded from RCSB, used and deleted
     * @param authChainId the author chain identifier ({@code auth_asym_id}) of the chain of the reference to align to (the tool output is for a single chain)
     * @throws NullPointerException     if an argument is {@code null} (thrown before anything is read, downloaded or written)
     * @throws IllegalArgumentException if {@code authChainId} is blank, {@code modelNumber} is below 1, the PDB ID is not valid,
     *                                   the chain or the model is not in the reference, the reference type is unknown, the tool
     *                                   cannot be detected, or (RNApolis) the lengths do not match
     * @throws IOException              if the tool output or the reference cannot be read or downloaded, or the output file cannot be written
     * @throws ParseException           if the tool output does not conform to the expected format
     */
    public void processToFile(File toolOutput, ToolType toolType, File outputFile, OutputFormat format, String pdbId, String authChainId)
        throws IOException, ParseException {
        processToFile(toolOutput, toolType, outputFile, format, pdbId, authChainId, 1);
    }

    /**
     * Parses the output of an annotation tool, downloads the mmCIF file of the structure from RCSB, aligns the
     * positions of the tool to the reference numbering and writes the result, in the requested format, to a file: the
     * file holds, in UTF-8, the string that {@link #process(File, ToolType, OutputFormat, String, String, int)} returns.
     * An existing output file is overwritten. If the result cannot be computed, the output file is not created
     * and an existing one is not changed.
     *
     * @param toolOutput the output file of the annotation tool, for a single chain
     * @param toolType the tool that generated the output (determines the parser)
     * @param outputFile the file where the output will be written
     * @param format the output format ({@link OutputFormat#BPSEQ}, {@link OutputFormat#BPSEQE}, {@link OutputFormat#RNAML} or {@link OutputFormat#JSON})
     * @param pdbId the PDB ID of the structure (four characters, such as {@code 4PLX}, or the extended form, such as {@code pdb_00004plx}): its mmCIF file is downloaded from RCSB, used and deleted
     * @param authChainId the author chain identifier ({@code auth_asym_id}) of the chain of the reference to align to (the tool output is for a single chain)
     * @param modelNumber the 1-based model of the reference (1 when omitted)
     * @throws NullPointerException     if an argument is {@code null} (thrown before anything is read, downloaded or written)
     * @throws IllegalArgumentException if {@code authChainId} is blank, {@code modelNumber} is below 1, the PDB ID is not valid,
     *                                   the chain or the model is not in the reference, the reference type is unknown, the tool
     *                                   cannot be detected, or (RNApolis) the lengths do not match
     * @throws IOException              if the tool output or the reference cannot be read or downloaded, or the output file cannot be written
     * @throws ParseException           if the tool output does not conform to the expected format
     */
    public void processToFile(File toolOutput, ToolType toolType, File outputFile, OutputFormat format, String pdbId, String authChainId, int modelNumber)
        throws IOException, ParseException {
        Objects.requireNonNull(toolOutput, "toolOutput");
        Objects.requireNonNull(toolType, "toolType");
        Objects.requireNonNull(outputFile, "outputFile");
        Objects.requireNonNull(format, "format");
        Objects.requireNonNull(pdbId, "pdbId");
        Objects.requireNonNull(authChainId, "authChainId");
        String output = process(toolOutput, toolType, format, pdbId, authChainId, modelNumber);
        Files.write(outputFile.toPath(), output.getBytes(StandardCharsets.UTF_8));
    }

    /**
     * Same as {@link #processToFile(File, File, OutputFormat, String, String, int)} but it uses model 1 of the reference.
     *
     * @param toolOutput the output file of the annotation tool, for a single chain
     * @param outputFile the file where the output will be written
     * @param format the output format ({@link OutputFormat#BPSEQ}, {@link OutputFormat#BPSEQE}, {@link OutputFormat#RNAML} or {@link OutputFormat#JSON})
     * @param pdbId the PDB ID of the structure (four characters, such as {@code 4PLX}, or the extended form, such as {@code pdb_00004plx}): its mmCIF file is downloaded from RCSB, used and deleted
     * @param authChainId the author chain identifier ({@code auth_asym_id}) of the chain of the reference to align to (the tool output is for a single chain)
     * @throws NullPointerException     if an argument is {@code null} (thrown before anything is read, downloaded or written)
     * @throws IllegalArgumentException if {@code authChainId} is blank, {@code modelNumber} is below 1, the PDB ID is not valid,
     *                                   the chain or the model is not in the reference, the reference type is unknown, the tool
     *                                   cannot be detected, or (RNApolis) the lengths do not match
     * @throws IOException              if the tool output or the reference cannot be read or downloaded, or the output file cannot be written
     * @throws ParseException           if the tool output does not conform to the expected format
     */
    public void processToFile(File toolOutput, File outputFile, OutputFormat format, String pdbId, String authChainId)
        throws IOException, ParseException {
        processToFile(toolOutput, outputFile, format, pdbId, authChainId, 1);
    }

    /**
     * Parses the output of an annotation tool, downloads the mmCIF file of the structure from RCSB, aligns the
     * positions of the tool to the reference numbering and writes the result, in the requested format, to a file: the
     * file holds, in UTF-8, the string that {@link #process(File, OutputFormat, String, String, int)} returns. It detects the tool automatically.
     * An existing output file is overwritten. If the result cannot be computed, the output file is not created
     * and an existing one is not changed.
     *
     * @param toolOutput the output file of the annotation tool, for a single chain
     * @param outputFile the file where the output will be written
     * @param format the output format ({@link OutputFormat#BPSEQ}, {@link OutputFormat#BPSEQE}, {@link OutputFormat#RNAML} or {@link OutputFormat#JSON})
     * @param pdbId the PDB ID of the structure (four characters, such as {@code 4PLX}, or the extended form, such as {@code pdb_00004plx}): its mmCIF file is downloaded from RCSB, used and deleted
     * @param authChainId the author chain identifier ({@code auth_asym_id}) of the chain of the reference to align to (the tool output is for a single chain)
     * @param modelNumber the 1-based model of the reference (1 when omitted)
     * @throws NullPointerException     if an argument is {@code null} (thrown before anything is read, downloaded or written)
     * @throws IllegalArgumentException if {@code authChainId} is blank, {@code modelNumber} is below 1, the PDB ID is not valid,
     *                                   the chain or the model is not in the reference, the reference type is unknown, the tool
     *                                   cannot be detected, or (RNApolis) the lengths do not match
     * @throws IOException              if the tool output or the reference cannot be read or downloaded, or the output file cannot be written
     * @throws ParseException           if the tool output does not conform to the expected format
     */
    public void processToFile(File toolOutput, File outputFile, OutputFormat format, String pdbId, String authChainId, int modelNumber)
        throws IOException, ParseException {
        Objects.requireNonNull(toolOutput, "toolOutput");
        Objects.requireNonNull(outputFile, "outputFile");
        Objects.requireNonNull(format, "format");
        Objects.requireNonNull(pdbId, "pdbId");
        Objects.requireNonNull(authChainId, "authChainId");
        String output = process(toolOutput, format, pdbId, authChainId, modelNumber);
        Files.write(outputFile.toPath(), output.getBytes(StandardCharsets.UTF_8));
    }

    // ------------------------------------------------------------------ //
    //  processLocal  (local reference file)
    // ------------------------------------------------------------------ //

    /**
     * Same as {@link #processLocal(File, ToolType, OutputFormat, File, String, int)} but it uses model 1 of the reference.
     *
     * @param toolOutput the output file of the annotation tool, for a single chain
     * @param toolType the tool that generated the output (determines the parser)
     * @param format the output format ({@link OutputFormat#BPSEQ}, {@link OutputFormat#BPSEQE}, {@link OutputFormat#RNAML} or {@link OutputFormat#JSON})
     * @param referenceFile the local reference structure: an mmCIF ({@code .cif}) or a PDB ({@code .pdb}, {@code .ent}) file
     * @param authChainId the author chain identifier ({@code auth_asym_id}) of the chain of the reference to align to (the tool output is for a single chain)
     * @return the structure in the requested format
     * @throws NullPointerException     if an argument is {@code null} (thrown before anything is read or downloaded)
     * @throws IllegalArgumentException if {@code authChainId} is blank, {@code modelNumber} is below 1, the PDB ID is not valid,
     *                                   the chain or the model is not in the reference, the reference type is unknown, the tool
     *                                   cannot be detected, or (RNApolis) the lengths do not match
     * @throws IOException              if the tool output or the reference cannot be read or downloaded
     * @throws ParseException           if the tool output does not conform to the expected format
     */
    public String processLocal(File toolOutput, ToolType toolType, OutputFormat format, File referenceFile, String authChainId)
        throws IOException, ParseException {
        return processLocal(toolOutput, toolType, format, referenceFile, authChainId, 1);
    }

    /**
     * Parses the output of an annotation tool and aligns its positions to the reference numbering read from a
     * local mmCIF or PDB file: the position of a residue in the full sequence of the chain of the reference
     * ({@code _entity_poly_seq.num}, from 1, with the residues without coordinates included; for a PDB file, or for
     * a chain of an mmCIF file without full sequence, the ordinal among the residues with atoms). The result is
     * the string of the requested format.
     *
     * <p>The output of the tool describes a single chain; {@code authChainId} selects the chain of the reference.
     * A residue whose own author chain, for the tools that report it, is not accepted for {@code authChainId} (it
     * must be equal to it; RNAview writes the chain in upper case, so for RNAview the comparison ignores the case, and
     * it can also write the last part of it) makes its pair be discarded, with a warning;
     * so do the pairs with a residue that cannot be found in the reference: it is not in it, has no coordinates, has an
     * ambiguous number or, for RNAview and bpnet, is at a position or has an author number that is not the one of the
     * reference. The reference is read
     * offline and, when downloaded, its temporary file is always deleted. See {@link ReferenceReindexer}.
     *
     * @param toolOutput the output file of the annotation tool, for a single chain
     * @param toolType the tool that generated the output (determines the parser)
     * @param format the output format ({@link OutputFormat#BPSEQ}, {@link OutputFormat#BPSEQE}, {@link OutputFormat#RNAML} or {@link OutputFormat#JSON})
     * @param referenceFile the local reference structure: an mmCIF ({@code .cif}) or a PDB ({@code .pdb}, {@code .ent}) file
     * @param authChainId the author chain identifier ({@code auth_asym_id}) of the chain of the reference to align to (the tool output is for a single chain)
     * @param modelNumber the 1-based model of the reference (1 when omitted)
     * @return the structure in the requested format
     * @throws NullPointerException     if an argument is {@code null} (thrown before anything is read or downloaded)
     * @throws IllegalArgumentException if {@code authChainId} is blank, {@code modelNumber} is below 1, the PDB ID is not valid,
     *                                   the chain or the model is not in the reference, the reference type is unknown, the tool
     *                                   cannot be detected, or (RNApolis) the lengths do not match
     * @throws IOException              if the tool output or the reference cannot be read or downloaded
     * @throws ParseException           if the tool output does not conform to the expected format
     */
    public String processLocal(File toolOutput, ToolType toolType, OutputFormat format, File referenceFile, String authChainId, int modelNumber)
        throws IOException, ParseException {
        Objects.requireNonNull(toolOutput, "toolOutput");
        Objects.requireNonNull(toolType, "toolType");
        Objects.requireNonNull(format, "format");
        Objects.requireNonNull(referenceFile, "referenceFile");
        Objects.requireNonNull(authChainId, "authChainId");
        Reindexed reindexed = reindexed(new ToolInput(toolOutput, null), toolType, referenceFile, null, authChainId, modelNumber);
        return export(reindexed, format);
    }

    /**
     * Same as {@link #processLocal(File, ToolType, OutputFormat, File, String, int)} but it detects the tool automatically, uses model 1 of the reference.
     *
     * @param toolOutput the output file of the annotation tool, for a single chain
     * @param format the output format ({@link OutputFormat#BPSEQ}, {@link OutputFormat#BPSEQE}, {@link OutputFormat#RNAML} or {@link OutputFormat#JSON})
     * @param referenceFile the local reference structure: an mmCIF ({@code .cif}) or a PDB ({@code .pdb}, {@code .ent}) file
     * @param authChainId the author chain identifier ({@code auth_asym_id}) of the chain of the reference to align to (the tool output is for a single chain)
     * @return the structure in the requested format
     * @throws NullPointerException     if an argument is {@code null} (thrown before anything is read or downloaded)
     * @throws IllegalArgumentException if {@code authChainId} is blank, {@code modelNumber} is below 1, the PDB ID is not valid,
     *                                   the chain or the model is not in the reference, the reference type is unknown, the tool
     *                                   cannot be detected, or (RNApolis) the lengths do not match
     * @throws IOException              if the tool output or the reference cannot be read or downloaded
     * @throws ParseException           if the tool output does not conform to the expected format
     */
    public String processLocal(File toolOutput, OutputFormat format, File referenceFile, String authChainId)
        throws IOException, ParseException {
        return processLocal(toolOutput, format, referenceFile, authChainId, 1);
    }

    /**
     * Same as {@link #processLocal(File, ToolType, OutputFormat, File, String, int)} but it detects the tool automatically.
     *
     * @param toolOutput the output file of the annotation tool, for a single chain
     * @param format the output format ({@link OutputFormat#BPSEQ}, {@link OutputFormat#BPSEQE}, {@link OutputFormat#RNAML} or {@link OutputFormat#JSON})
     * @param referenceFile the local reference structure: an mmCIF ({@code .cif}) or a PDB ({@code .pdb}, {@code .ent}) file
     * @param authChainId the author chain identifier ({@code auth_asym_id}) of the chain of the reference to align to (the tool output is for a single chain)
     * @param modelNumber the 1-based model of the reference (1 when omitted)
     * @return the structure in the requested format
     * @throws NullPointerException     if an argument is {@code null} (thrown before anything is read or downloaded)
     * @throws IllegalArgumentException if {@code authChainId} is blank, {@code modelNumber} is below 1, the PDB ID is not valid,
     *                                   the chain or the model is not in the reference, the reference type is unknown, the tool
     *                                   cannot be detected, or (RNApolis) the lengths do not match
     * @throws IOException              if the tool output or the reference cannot be read or downloaded
     * @throws ParseException           if the tool output does not conform to the expected format
     */
    public String processLocal(File toolOutput, OutputFormat format, File referenceFile, String authChainId, int modelNumber)
        throws IOException, ParseException {
        Objects.requireNonNull(toolOutput, "toolOutput");
        Objects.requireNonNull(format, "format");
        Objects.requireNonNull(referenceFile, "referenceFile");
        Objects.requireNonNull(authChainId, "authChainId");
        Reindexed reindexed = reindexed(new ToolInput(toolOutput, null), null, referenceFile, null, authChainId, modelNumber);
        return export(reindexed, format);
    }

    /**
     * Same as {@link #processLocal(File, ToolType, OutputFormat, File, String, int)} but it reads the tool output from a stream, uses model 1 of the reference.
     *
     * @param toolOutput the output of the annotation tool, for a single chain (the stream is not closed)
     * @param toolType the tool that generated the output (determines the parser)
     * @param format the output format ({@link OutputFormat#BPSEQ}, {@link OutputFormat#BPSEQE}, {@link OutputFormat#RNAML} or {@link OutputFormat#JSON})
     * @param referenceFile the local reference structure: an mmCIF ({@code .cif}) or a PDB ({@code .pdb}, {@code .ent}) file
     * @param authChainId the author chain identifier ({@code auth_asym_id}) of the chain of the reference to align to (the tool output is for a single chain)
     * @return the structure in the requested format
     * @throws NullPointerException     if an argument is {@code null} (thrown before anything is read or downloaded)
     * @throws IllegalArgumentException if {@code authChainId} is blank, {@code modelNumber} is below 1, the PDB ID is not valid,
     *                                   the chain or the model is not in the reference, the reference type is unknown, the tool
     *                                   cannot be detected, or (RNApolis) the lengths do not match
     * @throws IOException              if the tool output or the reference cannot be read or downloaded
     * @throws ParseException           if the tool output does not conform to the expected format
     */
    public String processLocal(InputStream toolOutput, ToolType toolType, OutputFormat format, File referenceFile, String authChainId)
        throws IOException, ParseException {
        return processLocal(toolOutput, toolType, format, referenceFile, authChainId, 1);
    }

    /**
     * Same as {@link #processLocal(File, ToolType, OutputFormat, File, String, int)} but it reads the tool output from a stream.
     *
     * @param toolOutput the output of the annotation tool, for a single chain (the stream is not closed)
     * @param toolType the tool that generated the output (determines the parser)
     * @param format the output format ({@link OutputFormat#BPSEQ}, {@link OutputFormat#BPSEQE}, {@link OutputFormat#RNAML} or {@link OutputFormat#JSON})
     * @param referenceFile the local reference structure: an mmCIF ({@code .cif}) or a PDB ({@code .pdb}, {@code .ent}) file
     * @param authChainId the author chain identifier ({@code auth_asym_id}) of the chain of the reference to align to (the tool output is for a single chain)
     * @param modelNumber the 1-based model of the reference (1 when omitted)
     * @return the structure in the requested format
     * @throws NullPointerException     if an argument is {@code null} (thrown before anything is read or downloaded)
     * @throws IllegalArgumentException if {@code authChainId} is blank, {@code modelNumber} is below 1, the PDB ID is not valid,
     *                                   the chain or the model is not in the reference, the reference type is unknown, the tool
     *                                   cannot be detected, or (RNApolis) the lengths do not match
     * @throws IOException              if the tool output or the reference cannot be read or downloaded
     * @throws ParseException           if the tool output does not conform to the expected format
     */
    public String processLocal(InputStream toolOutput, ToolType toolType, OutputFormat format, File referenceFile, String authChainId, int modelNumber)
        throws IOException, ParseException {
        Objects.requireNonNull(toolOutput, "toolOutput");
        Objects.requireNonNull(toolType, "toolType");
        Objects.requireNonNull(format, "format");
        Objects.requireNonNull(referenceFile, "referenceFile");
        Objects.requireNonNull(authChainId, "authChainId");
        Reindexed reindexed = reindexed(new ToolInput(null, toolOutput), toolType, referenceFile, null, authChainId, modelNumber);
        return export(reindexed, format);
    }

    /**
     * Same as {@link #processLocal(File, ToolType, OutputFormat, File, String, int)} but it reads the tool output from a stream, detects the tool automatically (the stream must support mark/reset, or is wrapped), uses model 1 of the reference.
     *
     * @param toolOutput the output of the annotation tool, for a single chain (the stream is not closed)
     * @param format the output format ({@link OutputFormat#BPSEQ}, {@link OutputFormat#BPSEQE}, {@link OutputFormat#RNAML} or {@link OutputFormat#JSON})
     * @param referenceFile the local reference structure: an mmCIF ({@code .cif}) or a PDB ({@code .pdb}, {@code .ent}) file
     * @param authChainId the author chain identifier ({@code auth_asym_id}) of the chain of the reference to align to (the tool output is for a single chain)
     * @return the structure in the requested format
     * @throws NullPointerException     if an argument is {@code null} (thrown before anything is read or downloaded)
     * @throws IllegalArgumentException if {@code authChainId} is blank, {@code modelNumber} is below 1, the PDB ID is not valid,
     *                                   the chain or the model is not in the reference, the reference type is unknown, the tool
     *                                   cannot be detected, or (RNApolis) the lengths do not match
     * @throws IOException              if the tool output or the reference cannot be read or downloaded
     * @throws ParseException           if the tool output does not conform to the expected format
     */
    public String processLocal(InputStream toolOutput, OutputFormat format, File referenceFile, String authChainId)
        throws IOException, ParseException {
        return processLocal(toolOutput, format, referenceFile, authChainId, 1);
    }

    /**
     * Same as {@link #processLocal(File, ToolType, OutputFormat, File, String, int)} but it reads the tool output from a stream, detects the tool automatically (the stream must support mark/reset, or is wrapped).
     *
     * @param toolOutput the output of the annotation tool, for a single chain (the stream is not closed)
     * @param format the output format ({@link OutputFormat#BPSEQ}, {@link OutputFormat#BPSEQE}, {@link OutputFormat#RNAML} or {@link OutputFormat#JSON})
     * @param referenceFile the local reference structure: an mmCIF ({@code .cif}) or a PDB ({@code .pdb}, {@code .ent}) file
     * @param authChainId the author chain identifier ({@code auth_asym_id}) of the chain of the reference to align to (the tool output is for a single chain)
     * @param modelNumber the 1-based model of the reference (1 when omitted)
     * @return the structure in the requested format
     * @throws NullPointerException     if an argument is {@code null} (thrown before anything is read or downloaded)
     * @throws IllegalArgumentException if {@code authChainId} is blank, {@code modelNumber} is below 1, the PDB ID is not valid,
     *                                   the chain or the model is not in the reference, the reference type is unknown, the tool
     *                                   cannot be detected, or (RNApolis) the lengths do not match
     * @throws IOException              if the tool output or the reference cannot be read or downloaded
     * @throws ParseException           if the tool output does not conform to the expected format
     */
    public String processLocal(InputStream toolOutput, OutputFormat format, File referenceFile, String authChainId, int modelNumber)
        throws IOException, ParseException {
        Objects.requireNonNull(toolOutput, "toolOutput");
        Objects.requireNonNull(format, "format");
        Objects.requireNonNull(referenceFile, "referenceFile");
        Objects.requireNonNull(authChainId, "authChainId");
        Reindexed reindexed = reindexed(new ToolInput(null, toolOutput), null, referenceFile, null, authChainId, modelNumber);
        return export(reindexed, format);
    }

    // ------------------------------------------------------------------ //
    //  processToFileLocal  (local reference file)
    // ------------------------------------------------------------------ //

    /**
     * Same as {@link #processToFileLocal(File, ToolType, File, OutputFormat, File, String, int)} but it uses model 1 of the reference.
     *
     * @param toolOutput the output file of the annotation tool, for a single chain
     * @param toolType the tool that generated the output (determines the parser)
     * @param outputFile the file where the output will be written
     * @param format the output format ({@link OutputFormat#BPSEQ}, {@link OutputFormat#BPSEQE}, {@link OutputFormat#RNAML} or {@link OutputFormat#JSON})
     * @param referenceFile the local reference structure: an mmCIF ({@code .cif}) or a PDB ({@code .pdb}, {@code .ent}) file
     * @param authChainId the author chain identifier ({@code auth_asym_id}) of the chain of the reference to align to (the tool output is for a single chain)
     * @throws NullPointerException     if an argument is {@code null} (thrown before anything is read, downloaded or written)
     * @throws IllegalArgumentException if {@code authChainId} is blank, {@code modelNumber} is below 1, the PDB ID is not valid,
     *                                   the chain or the model is not in the reference, the reference type is unknown, the tool
     *                                   cannot be detected, or (RNApolis) the lengths do not match
     * @throws IOException              if the tool output or the reference cannot be read or downloaded, or the output file cannot be written
     * @throws ParseException           if the tool output does not conform to the expected format
     */
    public void processToFileLocal(File toolOutput, ToolType toolType, File outputFile, OutputFormat format, File referenceFile, String authChainId)
        throws IOException, ParseException {
        processToFileLocal(toolOutput, toolType, outputFile, format, referenceFile, authChainId, 1);
    }

    /**
     * Parses the output of an annotation tool, aligns the positions of the tool to the reference numbering read from
     * a local mmCIF or PDB file and writes the result, in the requested format, to a file: the file holds, in UTF-8,
     * the string that {@link #processLocal(File, ToolType, OutputFormat, File, String, int)} returns.
     * An existing output file is overwritten. If the result cannot be computed, the output file is not created
     * and an existing one is not changed.
     *
     * @param toolOutput the output file of the annotation tool, for a single chain
     * @param toolType the tool that generated the output (determines the parser)
     * @param outputFile the file where the output will be written
     * @param format the output format ({@link OutputFormat#BPSEQ}, {@link OutputFormat#BPSEQE}, {@link OutputFormat#RNAML} or {@link OutputFormat#JSON})
     * @param referenceFile the local reference structure: an mmCIF ({@code .cif}) or a PDB ({@code .pdb}, {@code .ent}) file
     * @param authChainId the author chain identifier ({@code auth_asym_id}) of the chain of the reference to align to (the tool output is for a single chain)
     * @param modelNumber the 1-based model of the reference (1 when omitted)
     * @throws NullPointerException     if an argument is {@code null} (thrown before anything is read, downloaded or written)
     * @throws IllegalArgumentException if {@code authChainId} is blank, {@code modelNumber} is below 1, the PDB ID is not valid,
     *                                   the chain or the model is not in the reference, the reference type is unknown, the tool
     *                                   cannot be detected, or (RNApolis) the lengths do not match
     * @throws IOException              if the tool output or the reference cannot be read or downloaded, or the output file cannot be written
     * @throws ParseException           if the tool output does not conform to the expected format
     */
    public void processToFileLocal(File toolOutput, ToolType toolType, File outputFile, OutputFormat format, File referenceFile, String authChainId, int modelNumber)
        throws IOException, ParseException {
        Objects.requireNonNull(toolOutput, "toolOutput");
        Objects.requireNonNull(toolType, "toolType");
        Objects.requireNonNull(outputFile, "outputFile");
        Objects.requireNonNull(format, "format");
        Objects.requireNonNull(referenceFile, "referenceFile");
        Objects.requireNonNull(authChainId, "authChainId");
        String output = processLocal(toolOutput, toolType, format, referenceFile, authChainId, modelNumber);
        Files.write(outputFile.toPath(), output.getBytes(StandardCharsets.UTF_8));
    }

    /**
     * Same as {@link #processToFileLocal(File, File, OutputFormat, File, String, int)} but it uses model 1 of the reference.
     *
     * @param toolOutput the output file of the annotation tool, for a single chain
     * @param outputFile the file where the output will be written
     * @param format the output format ({@link OutputFormat#BPSEQ}, {@link OutputFormat#BPSEQE}, {@link OutputFormat#RNAML} or {@link OutputFormat#JSON})
     * @param referenceFile the local reference structure: an mmCIF ({@code .cif}) or a PDB ({@code .pdb}, {@code .ent}) file
     * @param authChainId the author chain identifier ({@code auth_asym_id}) of the chain of the reference to align to (the tool output is for a single chain)
     * @throws NullPointerException     if an argument is {@code null} (thrown before anything is read, downloaded or written)
     * @throws IllegalArgumentException if {@code authChainId} is blank, {@code modelNumber} is below 1, the PDB ID is not valid,
     *                                   the chain or the model is not in the reference, the reference type is unknown, the tool
     *                                   cannot be detected, or (RNApolis) the lengths do not match
     * @throws IOException              if the tool output or the reference cannot be read or downloaded, or the output file cannot be written
     * @throws ParseException           if the tool output does not conform to the expected format
     */
    public void processToFileLocal(File toolOutput, File outputFile, OutputFormat format, File referenceFile, String authChainId)
        throws IOException, ParseException {
        processToFileLocal(toolOutput, outputFile, format, referenceFile, authChainId, 1);
    }

    /**
     * Parses the output of an annotation tool, aligns the positions of the tool to the reference numbering read from
     * a local mmCIF or PDB file and writes the result, in the requested format, to a file: the file holds, in UTF-8,
     * the string that {@link #processLocal(File, OutputFormat, File, String, int)} returns. It detects the tool automatically.
     * An existing output file is overwritten. If the result cannot be computed, the output file is not created
     * and an existing one is not changed.
     *
     * @param toolOutput the output file of the annotation tool, for a single chain
     * @param outputFile the file where the output will be written
     * @param format the output format ({@link OutputFormat#BPSEQ}, {@link OutputFormat#BPSEQE}, {@link OutputFormat#RNAML} or {@link OutputFormat#JSON})
     * @param referenceFile the local reference structure: an mmCIF ({@code .cif}) or a PDB ({@code .pdb}, {@code .ent}) file
     * @param authChainId the author chain identifier ({@code auth_asym_id}) of the chain of the reference to align to (the tool output is for a single chain)
     * @param modelNumber the 1-based model of the reference (1 when omitted)
     * @throws NullPointerException     if an argument is {@code null} (thrown before anything is read, downloaded or written)
     * @throws IllegalArgumentException if {@code authChainId} is blank, {@code modelNumber} is below 1, the PDB ID is not valid,
     *                                   the chain or the model is not in the reference, the reference type is unknown, the tool
     *                                   cannot be detected, or (RNApolis) the lengths do not match
     * @throws IOException              if the tool output or the reference cannot be read or downloaded, or the output file cannot be written
     * @throws ParseException           if the tool output does not conform to the expected format
     */
    public void processToFileLocal(File toolOutput, File outputFile, OutputFormat format, File referenceFile, String authChainId, int modelNumber)
        throws IOException, ParseException {
        Objects.requireNonNull(toolOutput, "toolOutput");
        Objects.requireNonNull(outputFile, "outputFile");
        Objects.requireNonNull(format, "format");
        Objects.requireNonNull(referenceFile, "referenceFile");
        Objects.requireNonNull(authChainId, "authChainId");
        String output = processLocal(toolOutput, format, referenceFile, authChainId, modelNumber);
        Files.write(outputFile.toPath(), output.getBytes(StandardCharsets.UTF_8));
    }

    // ------------------------------------------------------------------ //
    //  parse  (reference downloaded from RCSB)  (returns the enriched structure)
    // ------------------------------------------------------------------ //

    /**
     * Same as {@link #parse(File, ToolType, String, String, int)} but it uses model 1 of the reference.
     *
     * @param toolOutput the output file of the annotation tool, for a single chain
     * @param toolType the tool that generated the output (determines the parser)
     * @param pdbId the PDB ID of the structure (four characters, such as {@code 4PLX}, or the extended form, such as {@code pdb_00004plx}): its mmCIF file is downloaded from RCSB, used and deleted
     * @param authChainId the author chain identifier ({@code auth_asym_id}) of the chain of the reference to align to (the tool output is for a single chain)
     * @return the enriched structure, with the positions of the reference
     * @throws NullPointerException     if an argument is {@code null} (thrown before anything is read or downloaded)
     * @throws IllegalArgumentException if {@code authChainId} is blank, {@code modelNumber} is below 1, the PDB ID is not valid,
     *                                   the chain or the model is not in the reference, the reference type is unknown, the tool
     *                                   cannot be detected, or (RNApolis) the lengths do not match
     * @throws IOException              if the tool output or the reference cannot be read or downloaded
     * @throws ParseException           if the tool output does not conform to the expected format
     */
    public EnrichedRNASecondaryStructure parse(File toolOutput, ToolType toolType, String pdbId, String authChainId)
        throws IOException, ParseException {
        return parse(toolOutput, toolType, pdbId, authChainId, 1);
    }

    /**
     * Parses the output of an annotation tool, downloads the mmCIF file of the structure from RCSB and aligns the
     * positions of the tool to the reference numbering (see {@link #process(File, ToolType, OutputFormat, String, String, int)}).
     * The result is the enriched structure, before any export.
     *
     * <p>The output of the tool describes a single chain; {@code authChainId} selects the chain of the reference.
     * A residue whose own author chain, for the tools that report it, is not accepted for {@code authChainId} (it
     * must be equal to it; RNAview writes the chain in upper case, so for RNAview the comparison ignores the case, and
     * it can also write the last part of it) makes its pair be discarded, with a warning;
     * so do the pairs with a residue that cannot be found in the reference: it is not in it, has no coordinates, has an
     * ambiguous number or, for RNAview and bpnet, is at a position or has an author number that is not the one of the
     * reference. The reference is read
     * offline and, when downloaded, its temporary file is always deleted. See {@link ReferenceReindexer}.
     *
     * @param toolOutput the output file of the annotation tool, for a single chain
     * @param toolType the tool that generated the output (determines the parser)
     * @param pdbId the PDB ID of the structure (four characters, such as {@code 4PLX}, or the extended form, such as {@code pdb_00004plx}): its mmCIF file is downloaded from RCSB, used and deleted
     * @param authChainId the author chain identifier ({@code auth_asym_id}) of the chain of the reference to align to (the tool output is for a single chain)
     * @param modelNumber the 1-based model of the reference (1 when omitted)
     * @return the enriched structure, with the positions of the reference
     * @throws NullPointerException     if an argument is {@code null} (thrown before anything is read or downloaded)
     * @throws IllegalArgumentException if {@code authChainId} is blank, {@code modelNumber} is below 1, the PDB ID is not valid,
     *                                   the chain or the model is not in the reference, the reference type is unknown, the tool
     *                                   cannot be detected, or (RNApolis) the lengths do not match
     * @throws IOException              if the tool output or the reference cannot be read or downloaded
     * @throws ParseException           if the tool output does not conform to the expected format
     */
    public EnrichedRNASecondaryStructure parse(File toolOutput, ToolType toolType, String pdbId, String authChainId, int modelNumber)
        throws IOException, ParseException {
        Objects.requireNonNull(toolOutput, "toolOutput");
        Objects.requireNonNull(toolType, "toolType");
        Objects.requireNonNull(pdbId, "pdbId");
        Objects.requireNonNull(authChainId, "authChainId");
        Reindexed reindexed = reindexed(new ToolInput(toolOutput, null), toolType, null, pdbId, authChainId, modelNumber);
        return enrich(reindexed);
    }

    /**
     * Same as {@link #parse(File, ToolType, String, String, int)} but it detects the tool automatically, uses model 1 of the reference.
     *
     * @param toolOutput the output file of the annotation tool, for a single chain
     * @param pdbId the PDB ID of the structure (four characters, such as {@code 4PLX}, or the extended form, such as {@code pdb_00004plx}): its mmCIF file is downloaded from RCSB, used and deleted
     * @param authChainId the author chain identifier ({@code auth_asym_id}) of the chain of the reference to align to (the tool output is for a single chain)
     * @return the enriched structure, with the positions of the reference
     * @throws NullPointerException     if an argument is {@code null} (thrown before anything is read or downloaded)
     * @throws IllegalArgumentException if {@code authChainId} is blank, {@code modelNumber} is below 1, the PDB ID is not valid,
     *                                   the chain or the model is not in the reference, the reference type is unknown, the tool
     *                                   cannot be detected, or (RNApolis) the lengths do not match
     * @throws IOException              if the tool output or the reference cannot be read or downloaded
     * @throws ParseException           if the tool output does not conform to the expected format
     */
    public EnrichedRNASecondaryStructure parse(File toolOutput, String pdbId, String authChainId)
        throws IOException, ParseException {
        return parse(toolOutput, pdbId, authChainId, 1);
    }

    /**
     * Same as {@link #parse(File, ToolType, String, String, int)} but it detects the tool automatically.
     *
     * @param toolOutput the output file of the annotation tool, for a single chain
     * @param pdbId the PDB ID of the structure (four characters, such as {@code 4PLX}, or the extended form, such as {@code pdb_00004plx}): its mmCIF file is downloaded from RCSB, used and deleted
     * @param authChainId the author chain identifier ({@code auth_asym_id}) of the chain of the reference to align to (the tool output is for a single chain)
     * @param modelNumber the 1-based model of the reference (1 when omitted)
     * @return the enriched structure, with the positions of the reference
     * @throws NullPointerException     if an argument is {@code null} (thrown before anything is read or downloaded)
     * @throws IllegalArgumentException if {@code authChainId} is blank, {@code modelNumber} is below 1, the PDB ID is not valid,
     *                                   the chain or the model is not in the reference, the reference type is unknown, the tool
     *                                   cannot be detected, or (RNApolis) the lengths do not match
     * @throws IOException              if the tool output or the reference cannot be read or downloaded
     * @throws ParseException           if the tool output does not conform to the expected format
     */
    public EnrichedRNASecondaryStructure parse(File toolOutput, String pdbId, String authChainId, int modelNumber)
        throws IOException, ParseException {
        Objects.requireNonNull(toolOutput, "toolOutput");
        Objects.requireNonNull(pdbId, "pdbId");
        Objects.requireNonNull(authChainId, "authChainId");
        Reindexed reindexed = reindexed(new ToolInput(toolOutput, null), null, null, pdbId, authChainId, modelNumber);
        return enrich(reindexed);
    }

    /**
     * Same as {@link #parse(File, ToolType, String, String, int)} but it reads the tool output from a stream, uses model 1 of the reference.
     *
     * @param toolOutput the output of the annotation tool, for a single chain (the stream is not closed)
     * @param toolType the tool that generated the output (determines the parser)
     * @param pdbId the PDB ID of the structure (four characters, such as {@code 4PLX}, or the extended form, such as {@code pdb_00004plx}): its mmCIF file is downloaded from RCSB, used and deleted
     * @param authChainId the author chain identifier ({@code auth_asym_id}) of the chain of the reference to align to (the tool output is for a single chain)
     * @return the enriched structure, with the positions of the reference
     * @throws NullPointerException     if an argument is {@code null} (thrown before anything is read or downloaded)
     * @throws IllegalArgumentException if {@code authChainId} is blank, {@code modelNumber} is below 1, the PDB ID is not valid,
     *                                   the chain or the model is not in the reference, the reference type is unknown, the tool
     *                                   cannot be detected, or (RNApolis) the lengths do not match
     * @throws IOException              if the tool output or the reference cannot be read or downloaded
     * @throws ParseException           if the tool output does not conform to the expected format
     */
    public EnrichedRNASecondaryStructure parse(InputStream toolOutput, ToolType toolType, String pdbId, String authChainId)
        throws IOException, ParseException {
        return parse(toolOutput, toolType, pdbId, authChainId, 1);
    }

    /**
     * Same as {@link #parse(File, ToolType, String, String, int)} but it reads the tool output from a stream.
     *
     * @param toolOutput the output of the annotation tool, for a single chain (the stream is not closed)
     * @param toolType the tool that generated the output (determines the parser)
     * @param pdbId the PDB ID of the structure (four characters, such as {@code 4PLX}, or the extended form, such as {@code pdb_00004plx}): its mmCIF file is downloaded from RCSB, used and deleted
     * @param authChainId the author chain identifier ({@code auth_asym_id}) of the chain of the reference to align to (the tool output is for a single chain)
     * @param modelNumber the 1-based model of the reference (1 when omitted)
     * @return the enriched structure, with the positions of the reference
     * @throws NullPointerException     if an argument is {@code null} (thrown before anything is read or downloaded)
     * @throws IllegalArgumentException if {@code authChainId} is blank, {@code modelNumber} is below 1, the PDB ID is not valid,
     *                                   the chain or the model is not in the reference, the reference type is unknown, the tool
     *                                   cannot be detected, or (RNApolis) the lengths do not match
     * @throws IOException              if the tool output or the reference cannot be read or downloaded
     * @throws ParseException           if the tool output does not conform to the expected format
     */
    public EnrichedRNASecondaryStructure parse(InputStream toolOutput, ToolType toolType, String pdbId, String authChainId, int modelNumber)
        throws IOException, ParseException {
        Objects.requireNonNull(toolOutput, "toolOutput");
        Objects.requireNonNull(toolType, "toolType");
        Objects.requireNonNull(pdbId, "pdbId");
        Objects.requireNonNull(authChainId, "authChainId");
        Reindexed reindexed = reindexed(new ToolInput(null, toolOutput), toolType, null, pdbId, authChainId, modelNumber);
        return enrich(reindexed);
    }

    /**
     * Same as {@link #parse(File, ToolType, String, String, int)} but it reads the tool output from a stream, detects the tool automatically (the stream must support mark/reset, or is wrapped), uses model 1 of the reference.
     *
     * @param toolOutput the output of the annotation tool, for a single chain (the stream is not closed)
     * @param pdbId the PDB ID of the structure (four characters, such as {@code 4PLX}, or the extended form, such as {@code pdb_00004plx}): its mmCIF file is downloaded from RCSB, used and deleted
     * @param authChainId the author chain identifier ({@code auth_asym_id}) of the chain of the reference to align to (the tool output is for a single chain)
     * @return the enriched structure, with the positions of the reference
     * @throws NullPointerException     if an argument is {@code null} (thrown before anything is read or downloaded)
     * @throws IllegalArgumentException if {@code authChainId} is blank, {@code modelNumber} is below 1, the PDB ID is not valid,
     *                                   the chain or the model is not in the reference, the reference type is unknown, the tool
     *                                   cannot be detected, or (RNApolis) the lengths do not match
     * @throws IOException              if the tool output or the reference cannot be read or downloaded
     * @throws ParseException           if the tool output does not conform to the expected format
     */
    public EnrichedRNASecondaryStructure parse(InputStream toolOutput, String pdbId, String authChainId)
        throws IOException, ParseException {
        return parse(toolOutput, pdbId, authChainId, 1);
    }

    /**
     * Same as {@link #parse(File, ToolType, String, String, int)} but it reads the tool output from a stream, detects the tool automatically (the stream must support mark/reset, or is wrapped).
     *
     * @param toolOutput the output of the annotation tool, for a single chain (the stream is not closed)
     * @param pdbId the PDB ID of the structure (four characters, such as {@code 4PLX}, or the extended form, such as {@code pdb_00004plx}): its mmCIF file is downloaded from RCSB, used and deleted
     * @param authChainId the author chain identifier ({@code auth_asym_id}) of the chain of the reference to align to (the tool output is for a single chain)
     * @param modelNumber the 1-based model of the reference (1 when omitted)
     * @return the enriched structure, with the positions of the reference
     * @throws NullPointerException     if an argument is {@code null} (thrown before anything is read or downloaded)
     * @throws IllegalArgumentException if {@code authChainId} is blank, {@code modelNumber} is below 1, the PDB ID is not valid,
     *                                   the chain or the model is not in the reference, the reference type is unknown, the tool
     *                                   cannot be detected, or (RNApolis) the lengths do not match
     * @throws IOException              if the tool output or the reference cannot be read or downloaded
     * @throws ParseException           if the tool output does not conform to the expected format
     */
    public EnrichedRNASecondaryStructure parse(InputStream toolOutput, String pdbId, String authChainId, int modelNumber)
        throws IOException, ParseException {
        Objects.requireNonNull(toolOutput, "toolOutput");
        Objects.requireNonNull(pdbId, "pdbId");
        Objects.requireNonNull(authChainId, "authChainId");
        Reindexed reindexed = reindexed(new ToolInput(null, toolOutput), null, null, pdbId, authChainId, modelNumber);
        return enrich(reindexed);
    }

    // ------------------------------------------------------------------ //
    //  parseLocal  (local reference file)  (returns the enriched structure)
    // ------------------------------------------------------------------ //

    /**
     * Same as {@link #parseLocal(File, ToolType, File, String, int)} but it uses model 1 of the reference.
     *
     * @param toolOutput the output file of the annotation tool, for a single chain
     * @param toolType the tool that generated the output (determines the parser)
     * @param referenceFile the local reference structure: an mmCIF ({@code .cif}) or a PDB ({@code .pdb}, {@code .ent}) file
     * @param authChainId the author chain identifier ({@code auth_asym_id}) of the chain of the reference to align to (the tool output is for a single chain)
     * @return the enriched structure, with the positions of the reference
     * @throws NullPointerException     if an argument is {@code null} (thrown before anything is read or downloaded)
     * @throws IllegalArgumentException if {@code authChainId} is blank, {@code modelNumber} is below 1, the PDB ID is not valid,
     *                                   the chain or the model is not in the reference, the reference type is unknown, the tool
     *                                   cannot be detected, or (RNApolis) the lengths do not match
     * @throws IOException              if the tool output or the reference cannot be read or downloaded
     * @throws ParseException           if the tool output does not conform to the expected format
     */
    public EnrichedRNASecondaryStructure parseLocal(File toolOutput, ToolType toolType, File referenceFile, String authChainId)
        throws IOException, ParseException {
        return parseLocal(toolOutput, toolType, referenceFile, authChainId, 1);
    }

    /**
     * Parses the output of an annotation tool and aligns its positions to the reference numbering read from a
     * local mmCIF or PDB file (see {@link #processLocal(File, ToolType, OutputFormat, File, String, int)}).
     * The result is the enriched structure, before any export.
     *
     * <p>The output of the tool describes a single chain; {@code authChainId} selects the chain of the reference.
     * A residue whose own author chain, for the tools that report it, is not accepted for {@code authChainId} (it
     * must be equal to it; RNAview writes the chain in upper case, so for RNAview the comparison ignores the case, and
     * it can also write the last part of it) makes its pair be discarded, with a warning;
     * so do the pairs with a residue that cannot be found in the reference: it is not in it, has no coordinates, has an
     * ambiguous number or, for RNAview and bpnet, is at a position or has an author number that is not the one of the
     * reference. The reference is read
     * offline and, when downloaded, its temporary file is always deleted. See {@link ReferenceReindexer}.
     *
     * @param toolOutput the output file of the annotation tool, for a single chain
     * @param toolType the tool that generated the output (determines the parser)
     * @param referenceFile the local reference structure: an mmCIF ({@code .cif}) or a PDB ({@code .pdb}, {@code .ent}) file
     * @param authChainId the author chain identifier ({@code auth_asym_id}) of the chain of the reference to align to (the tool output is for a single chain)
     * @param modelNumber the 1-based model of the reference (1 when omitted)
     * @return the enriched structure, with the positions of the reference
     * @throws NullPointerException     if an argument is {@code null} (thrown before anything is read or downloaded)
     * @throws IllegalArgumentException if {@code authChainId} is blank, {@code modelNumber} is below 1, the PDB ID is not valid,
     *                                   the chain or the model is not in the reference, the reference type is unknown, the tool
     *                                   cannot be detected, or (RNApolis) the lengths do not match
     * @throws IOException              if the tool output or the reference cannot be read or downloaded
     * @throws ParseException           if the tool output does not conform to the expected format
     */
    public EnrichedRNASecondaryStructure parseLocal(File toolOutput, ToolType toolType, File referenceFile, String authChainId, int modelNumber)
        throws IOException, ParseException {
        Objects.requireNonNull(toolOutput, "toolOutput");
        Objects.requireNonNull(toolType, "toolType");
        Objects.requireNonNull(referenceFile, "referenceFile");
        Objects.requireNonNull(authChainId, "authChainId");
        Reindexed reindexed = reindexed(new ToolInput(toolOutput, null), toolType, referenceFile, null, authChainId, modelNumber);
        return enrich(reindexed);
    }

    /**
     * Same as {@link #parseLocal(File, ToolType, File, String, int)} but it detects the tool automatically, uses model 1 of the reference.
     *
     * @param toolOutput the output file of the annotation tool, for a single chain
     * @param referenceFile the local reference structure: an mmCIF ({@code .cif}) or a PDB ({@code .pdb}, {@code .ent}) file
     * @param authChainId the author chain identifier ({@code auth_asym_id}) of the chain of the reference to align to (the tool output is for a single chain)
     * @return the enriched structure, with the positions of the reference
     * @throws NullPointerException     if an argument is {@code null} (thrown before anything is read or downloaded)
     * @throws IllegalArgumentException if {@code authChainId} is blank, {@code modelNumber} is below 1, the PDB ID is not valid,
     *                                   the chain or the model is not in the reference, the reference type is unknown, the tool
     *                                   cannot be detected, or (RNApolis) the lengths do not match
     * @throws IOException              if the tool output or the reference cannot be read or downloaded
     * @throws ParseException           if the tool output does not conform to the expected format
     */
    public EnrichedRNASecondaryStructure parseLocal(File toolOutput, File referenceFile, String authChainId)
        throws IOException, ParseException {
        return parseLocal(toolOutput, referenceFile, authChainId, 1);
    }

    /**
     * Same as {@link #parseLocal(File, ToolType, File, String, int)} but it detects the tool automatically.
     *
     * @param toolOutput the output file of the annotation tool, for a single chain
     * @param referenceFile the local reference structure: an mmCIF ({@code .cif}) or a PDB ({@code .pdb}, {@code .ent}) file
     * @param authChainId the author chain identifier ({@code auth_asym_id}) of the chain of the reference to align to (the tool output is for a single chain)
     * @param modelNumber the 1-based model of the reference (1 when omitted)
     * @return the enriched structure, with the positions of the reference
     * @throws NullPointerException     if an argument is {@code null} (thrown before anything is read or downloaded)
     * @throws IllegalArgumentException if {@code authChainId} is blank, {@code modelNumber} is below 1, the PDB ID is not valid,
     *                                   the chain or the model is not in the reference, the reference type is unknown, the tool
     *                                   cannot be detected, or (RNApolis) the lengths do not match
     * @throws IOException              if the tool output or the reference cannot be read or downloaded
     * @throws ParseException           if the tool output does not conform to the expected format
     */
    public EnrichedRNASecondaryStructure parseLocal(File toolOutput, File referenceFile, String authChainId, int modelNumber)
        throws IOException, ParseException {
        Objects.requireNonNull(toolOutput, "toolOutput");
        Objects.requireNonNull(referenceFile, "referenceFile");
        Objects.requireNonNull(authChainId, "authChainId");
        Reindexed reindexed = reindexed(new ToolInput(toolOutput, null), null, referenceFile, null, authChainId, modelNumber);
        return enrich(reindexed);
    }

    /**
     * Same as {@link #parseLocal(File, ToolType, File, String, int)} but it reads the tool output from a stream, uses model 1 of the reference.
     *
     * @param toolOutput the output of the annotation tool, for a single chain (the stream is not closed)
     * @param toolType the tool that generated the output (determines the parser)
     * @param referenceFile the local reference structure: an mmCIF ({@code .cif}) or a PDB ({@code .pdb}, {@code .ent}) file
     * @param authChainId the author chain identifier ({@code auth_asym_id}) of the chain of the reference to align to (the tool output is for a single chain)
     * @return the enriched structure, with the positions of the reference
     * @throws NullPointerException     if an argument is {@code null} (thrown before anything is read or downloaded)
     * @throws IllegalArgumentException if {@code authChainId} is blank, {@code modelNumber} is below 1, the PDB ID is not valid,
     *                                   the chain or the model is not in the reference, the reference type is unknown, the tool
     *                                   cannot be detected, or (RNApolis) the lengths do not match
     * @throws IOException              if the tool output or the reference cannot be read or downloaded
     * @throws ParseException           if the tool output does not conform to the expected format
     */
    public EnrichedRNASecondaryStructure parseLocal(InputStream toolOutput, ToolType toolType, File referenceFile, String authChainId)
        throws IOException, ParseException {
        return parseLocal(toolOutput, toolType, referenceFile, authChainId, 1);
    }

    /**
     * Same as {@link #parseLocal(File, ToolType, File, String, int)} but it reads the tool output from a stream.
     *
     * @param toolOutput the output of the annotation tool, for a single chain (the stream is not closed)
     * @param toolType the tool that generated the output (determines the parser)
     * @param referenceFile the local reference structure: an mmCIF ({@code .cif}) or a PDB ({@code .pdb}, {@code .ent}) file
     * @param authChainId the author chain identifier ({@code auth_asym_id}) of the chain of the reference to align to (the tool output is for a single chain)
     * @param modelNumber the 1-based model of the reference (1 when omitted)
     * @return the enriched structure, with the positions of the reference
     * @throws NullPointerException     if an argument is {@code null} (thrown before anything is read or downloaded)
     * @throws IllegalArgumentException if {@code authChainId} is blank, {@code modelNumber} is below 1, the PDB ID is not valid,
     *                                   the chain or the model is not in the reference, the reference type is unknown, the tool
     *                                   cannot be detected, or (RNApolis) the lengths do not match
     * @throws IOException              if the tool output or the reference cannot be read or downloaded
     * @throws ParseException           if the tool output does not conform to the expected format
     */
    public EnrichedRNASecondaryStructure parseLocal(InputStream toolOutput, ToolType toolType, File referenceFile, String authChainId, int modelNumber)
        throws IOException, ParseException {
        Objects.requireNonNull(toolOutput, "toolOutput");
        Objects.requireNonNull(toolType, "toolType");
        Objects.requireNonNull(referenceFile, "referenceFile");
        Objects.requireNonNull(authChainId, "authChainId");
        Reindexed reindexed = reindexed(new ToolInput(null, toolOutput), toolType, referenceFile, null, authChainId, modelNumber);
        return enrich(reindexed);
    }

    /**
     * Same as {@link #parseLocal(File, ToolType, File, String, int)} but it reads the tool output from a stream, detects the tool automatically (the stream must support mark/reset, or is wrapped), uses model 1 of the reference.
     *
     * @param toolOutput the output of the annotation tool, for a single chain (the stream is not closed)
     * @param referenceFile the local reference structure: an mmCIF ({@code .cif}) or a PDB ({@code .pdb}, {@code .ent}) file
     * @param authChainId the author chain identifier ({@code auth_asym_id}) of the chain of the reference to align to (the tool output is for a single chain)
     * @return the enriched structure, with the positions of the reference
     * @throws NullPointerException     if an argument is {@code null} (thrown before anything is read or downloaded)
     * @throws IllegalArgumentException if {@code authChainId} is blank, {@code modelNumber} is below 1, the PDB ID is not valid,
     *                                   the chain or the model is not in the reference, the reference type is unknown, the tool
     *                                   cannot be detected, or (RNApolis) the lengths do not match
     * @throws IOException              if the tool output or the reference cannot be read or downloaded
     * @throws ParseException           if the tool output does not conform to the expected format
     */
    public EnrichedRNASecondaryStructure parseLocal(InputStream toolOutput, File referenceFile, String authChainId)
        throws IOException, ParseException {
        return parseLocal(toolOutput, referenceFile, authChainId, 1);
    }

    /**
     * Same as {@link #parseLocal(File, ToolType, File, String, int)} but it reads the tool output from a stream, detects the tool automatically (the stream must support mark/reset, or is wrapped).
     *
     * @param toolOutput the output of the annotation tool, for a single chain (the stream is not closed)
     * @param referenceFile the local reference structure: an mmCIF ({@code .cif}) or a PDB ({@code .pdb}, {@code .ent}) file
     * @param authChainId the author chain identifier ({@code auth_asym_id}) of the chain of the reference to align to (the tool output is for a single chain)
     * @param modelNumber the 1-based model of the reference (1 when omitted)
     * @return the enriched structure, with the positions of the reference
     * @throws NullPointerException     if an argument is {@code null} (thrown before anything is read or downloaded)
     * @throws IllegalArgumentException if {@code authChainId} is blank, {@code modelNumber} is below 1, the PDB ID is not valid,
     *                                   the chain or the model is not in the reference, the reference type is unknown, the tool
     *                                   cannot be detected, or (RNApolis) the lengths do not match
     * @throws IOException              if the tool output or the reference cannot be read or downloaded
     * @throws ParseException           if the tool output does not conform to the expected format
     */
    public EnrichedRNASecondaryStructure parseLocal(InputStream toolOutput, File referenceFile, String authChainId, int modelNumber)
        throws IOException, ParseException {
        Objects.requireNonNull(toolOutput, "toolOutput");
        Objects.requireNonNull(referenceFile, "referenceFile");
        Objects.requireNonNull(authChainId, "authChainId");
        Reindexed reindexed = reindexed(new ToolInput(null, toolOutput), null, referenceFile, null, authChainId, modelNumber);
        return enrich(reindexed);
    }

    // ------------------------------------------------------------------ //
    //  Common path of the methods with a reference                       //
    // ------------------------------------------------------------------ //

    /** The tool output: a file or a stream (exactly one is not {@code null}). */
    private record ToolInput(File file, InputStream stream) {}

    /** A structure aligned to the reference, with the tool it comes from (detected, when it was not given). */
    private record Reindexed(ExtendedRNASecondaryStructure structure, ToolType toolType, ChainReference reference) {}

    /**
     * The single path every method with a reference goes through: validation, reference, parsing, alignment.
     *
     * @param toolType      the tool, or {@code null} to detect it
     * @param referenceFile the local reference, or {@code null} when {@code pdbId} is given
     * @param pdbId         the PDB ID to download the reference for, or {@code null} for a local reference
     */
    private Reindexed reindexed(
        ToolInput input,
        ToolType toolType,
        File referenceFile,
        String pdbId,
        String authChainId,
        int modelNumber
    ) throws IOException, ParseException {
        if (authChainId.isBlank()) {
            throw new IllegalArgumentException("authChainId must not be blank");
        }
        if (modelNumber < 1) {
            throw new IllegalArgumentException("modelNumber must be >= 1: " + modelNumber);
        }
        if (pdbId != null) {
            RcsbCifDownloader.requireValidPdbId(pdbId);
        }

        ChainReference reference = pdbId != null
            ? readDownloadedReference(pdbId, authChainId, modelNumber)
            : ChainReferenceReader.read(referenceFile, authChainId, modelNumber);

        if (input.file() != null) {
            try (InputStream is = new FileInputStream(input.file())) {
                return parseAndReindex(is, toolType, reference);
            }
        }
        return parseAndReindex(input.stream(), toolType, reference);
    }

    /** Downloads the mmCIF, reads the reference and always deletes the temporary file. */
    private ChainReference readDownloadedReference(String pdbId, String authChainId, int modelNumber) throws IOException {
        File downloaded = Objects.requireNonNull(downloader.download(pdbId), "the downloader returned no file");
        try {
            return ChainReferenceReader.read(downloaded, authChainId, modelNumber);
        } finally {
            try {
                Files.deleteIfExists(downloaded.toPath());
            } catch (IOException e) {
                logger.warn("Cannot delete the temporary file {}: {}", downloaded, e.toString());
            }
        }
    }

    private static Reindexed parseAndReindex(InputStream stream, ToolType toolType, ChainReference reference)
        throws IOException, ParseException {
        InputStream in = stream;
        ToolType type = toolType;
        if (type == null) {
            BufferedInputStream buffered = new BufferedInputStream(stream);
            type = ParserFactory.detectTool(buffered);
            in = buffered;
        }
        ExtendedRNASecondaryStructure parsed = ParserFactory.getParser(type).parse(in);
        return new Reindexed(ReferenceReindexer.reindex(parsed, type, reference), type, reference);
    }

    private String export(Reindexed reindexed, OutputFormat format) {
        ExtendedRNASecondaryStructure structure = reindexed.structure();
        return switch (format) {
            case BPSEQ -> this.exporter.printCanonicalBPSEQ(structure);
            case BPSEQE -> this.exporter.printExtendedBPSEQ(structure);
            case JSON -> this.jsonExporter.export(enrich(reindexed));
            case RNAML -> this.rnamlExporter.export(enrich(reindexed));
        };
    }

    /** Enriches an aligned structure, with the reference it was aligned to (so the residue table is complete). */
    private static EnrichedRNASecondaryStructure enrich(Reindexed reindexed) {
        return RnaModelEnricher.enrich(reindexed.structure(), reindexed.toolType(), reindexed.reference());
    }
}
