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

/**
 * ANTLR 4 grammar for barnaba output files.
 *
 * This parser defines the grammar rules used to parse barnaba interaction files.
 * The input typically consists of residue pairs with their positions and
 * interaction annotations (base pairing, stacking, etc.).
 *
 * @author Francesco Palozzi
 */
grammar BarnabaGrammar;


// ------------------------------------
// Parser rules
// ------------------------------------

barnabaFile: commentLine* interactionLine* EOF;        // File with optional comments then interactions

residueSpec: RESIDUE;                                  // A single token, taken apart by the listener

interactionLine: residueSpec residueSpec ANNOTATION;   // Two residues + interaction type

commentLine: COMMENT;                                  // Single comment line


// ------------------------------------
// Lexer rules
// ------------------------------------

// A whole residue, name_index_chain, e.g. A_1_0, 4SU_8_0, A_-3_0. One token, so that a name of several characters
// cannot be confused with an annotation or an integer
RESIDUE: [A-Za-z0-9] [A-Za-z0-9_]* '_' '-'? DIGITS '_' DIGITS;

fragment DIGITS: [0-9]+;

ANNOTATION: ( [GUWCHS] [GUWCHS] [ct] )                 // Base-pair edge annotation (e.g., WWc)
          | ( [<>] [<>] )                              // Stack annotations: >>, <<, <>, ><
          | 'XXX';                                     // Unknown annotation placeholder

COMMENT: '#' ~[\r\n]+;                                 // Line comment (ignored)

WS: [ \t\r\n]+ -> skip;                                // Skip whitespace
