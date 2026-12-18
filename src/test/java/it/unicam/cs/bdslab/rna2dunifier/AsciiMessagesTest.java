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

package it.unicam.cs.bdslab.rna2dunifier;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.stream.Stream;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;

/**
 * The messages that the library logs or throws are plain ASCII: a console or a log file that does not use UTF-8 (typical of
 * Windows) shows a dash, an arrow or a non-breaking hyphen as {@code ?} or as other symbols.
 *
 * <p>This is a check on the source, not on the behaviour: it reads every {@code .java} file of {@code src/main/java}
 * (the path is relative to the root of the project, where Maven runs the tests; if it is not found the test fails, it does not
 * pass without looking) and looks for a character that is not ASCII inside a string literal between double quotes, or inside a
 * text block. The comments and the Javadoc are not looked at, whatever they hold, whether they take a whole line or follow
 * code on the same line; a quote that is escaped ({@code \"}) does not end a string, and a character literal such as
 * {@code '"'} does not start one.
 */
@DisplayName("Messages of the library are ASCII")
class AsciiMessagesTest {

    private static final Path MAIN_SOURCES = Path.of("src", "main", "java");

    /**
     * The string literals of a source that hold a character that is not ASCII, as {@code name:line: text}.
     *
     * @param source the text of a Java file
     * @param name   what to call it in the result
     */
    static List<String> nonAsciiStringLiterals(String source, String name) {
        List<String> found = new ArrayList<>();
        int line = 1;
        int startLine = 1;
        StringBuilder literal = new StringBuilder();
        enum State {
            CODE,
            LINE_COMMENT,
            BLOCK_COMMENT,
            STRING,
            TEXT_BLOCK,
            CHAR
        }
        State state = State.CODE;
        int n = source.length();
        for (int i = 0; i < n; i++) {
            char c = source.charAt(i);
            if (c == '\n') line++;
            switch (state) {
                case CODE -> {
                    if (source.startsWith("//", i)) {
                        state = State.LINE_COMMENT;
                        i++;
                    } else if (source.startsWith("/*", i)) {
                        state = State.BLOCK_COMMENT;
                        i++;
                    } else if (source.startsWith("\"\"\"", i)) {
                        state = State.TEXT_BLOCK;
                        startLine = line;
                        literal.setLength(0);
                        i += 2;
                    } else if (c == '"') {
                        state = State.STRING;
                        startLine = line;
                        literal.setLength(0);
                    } else if (c == '\'') {
                        state = State.CHAR;
                    }
                }
                case LINE_COMMENT -> {
                    if (c == '\n') state = State.CODE;
                }
                case BLOCK_COMMENT -> {
                    if (source.startsWith("*/", i)) {
                        state = State.CODE;
                        i++;
                    }
                }
                case STRING -> {
                    if (c == '\\' && i + 1 < n) {
                        literal.append(c).append(source.charAt(i + 1));
                        i++;
                    } else if (c == '"') {
                        report(found, name, startLine, literal);
                        state = State.CODE;
                    } else {
                        literal.append(c);
                    }
                }
                case TEXT_BLOCK -> {
                    if (source.startsWith("\"\"\"", i)) {
                        report(found, name, startLine, literal);
                        state = State.CODE;
                        i += 2;
                    } else {
                        literal.append(c);
                    }
                }
                case CHAR -> {
                    if (c == '\\' && i + 1 < n) {
                        i++;
                    } else if (c == '\'') {
                        state = State.CODE;
                    }
                }
            }
        }
        return found;
    }

    private static void report(List<String> found, String name, int line, CharSequence literal) {
        boolean nonAscii = literal.chars().anyMatch(ch -> ch > 127);
        if (nonAscii) found.add(name + ":" + line + ": " + literal);
    }

    @Test
    @DisplayName("no string literal of src/main/java has a character that is not ASCII")
    void noNonAsciiInStringLiteralsOfTheMainSources() throws IOException {
        assertTrue(
            Files.isDirectory(MAIN_SOURCES),
            "The sources are not at " + MAIN_SOURCES.toAbsolutePath() + ": the tests must run from the root of the project"
        );
        List<String> found = new ArrayList<>();
        int files = 0;
        try (Stream<Path> walk = Files.walk(MAIN_SOURCES)) {
            for (Path file : walk.filter(p -> p.toString().endsWith(".java")).sorted().toList()) {
                files++;
                String source = Files.readString(file, StandardCharsets.UTF_8);
                found.addAll(nonAsciiStringLiterals(source, MAIN_SOURCES.relativize(file).toString().replace('\\', '/')));
            }
        }
        assertTrue(files > 30, "The Java files of src/main/java were not found: " + files);
        assertEquals(List.of(), found, "String literals with a character that is not ASCII (file:line: text)");
    }

    @Test
    @DisplayName("the detector finds an arrow, a dash and a non-breaking hyphen in a string, with the line")
    void detectorFindsNonAsciiInStrings() {
        String source =
            "class A {\n" +
            "    void f() {\n" +
            "        logger.warn(\"Mapped {} \u2192 index {}\", a, b);\n" +
            "        logger.warn(\"Uncommon residue '{}' \u2013 transforming\", a);\n" +
            "        logger.debug(\"mc\u2011annotate\");\n" +
            "        String ok = \"plain -> ascii\";\n" +
            "        String escaped = \"a \\\" \u2013 b\";\n" +
            "        String block = \"\"\"\n" +
            "            text \u2192 block\n" +
            "            \"\"\";\n" +
            "    }\n" +
            "}\n";

        List<String> found = nonAsciiStringLiterals(source, "A.java");

        assertEquals(5, found.size(), found.toString());
        assertTrue(found.get(0).startsWith("A.java:3: Mapped"));
        assertTrue(found.get(1).startsWith("A.java:4: Uncommon residue"));
        assertTrue(found.get(2).startsWith("A.java:5: mc"));
        assertTrue(found.get(3).startsWith("A.java:7: a "), "a quote that is escaped does not end the string: " + found.get(3));
        assertTrue(found.get(4).startsWith("A.java:8: "), "a text block is reported at the line where it starts: " + found.get(4));
    }

    @Test
    @DisplayName("the detector does not report comments, Javadoc, comments after code, or a quote in a character literal")
    void detectorIgnoresComments() {
        String source =
            "/** Javadoc with \u2192 and \u2013 and \"quotes \u2192\" */\n" +
            "class A {\n" +
            "    // a line comment \u2192 \"string \u2013 inside a comment\"\n" +
            "    /* a block comment \u2013\n" +
            "     * on two lines \u2192 */\n" +
            "    void f() {\n" +
            "        int x = 1; // after code \u2192 \"not a string \u2013\"\n" +
            "        char quote = '\"';\n" +
            "        char escapedQuote = '\\\"';\n" +
            "        String ok = \"ascii only\"; /* trailing \u2013 */\n" +
            "    }\n" +
            "}\n";

        assertEquals(List.of(), nonAsciiStringLiterals(source, "A.java"));
    }
}
