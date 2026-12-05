/*
 * Copyright 2026 Federico Di Petta, Leonardo Castignani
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
 * ANTLR 4 grammar for the text output of FR3D (files named like {@code *_basepair.txt}),
 * adapted from a grammar provided by Federico Di Petta.
 *
 * One interaction per line, four columns separated by a TAB: unit id, family, unit id, crossing.
 * A unit id has the fields PDB|model|chain|residue name|residue number, followed by the optional
 * fields atom, alternate location, insertion code and symmetry.
 */
grammar Fr3dTextGrammar;

fr3dFile : (interaction? NEWLINE)* interaction? EOF ;
interaction : left=unit TAB kind=field TAB right=unit TAB INTEGER ;

// Unit IDs omit trailing empty fields: atom, alternate location, insertion code, symmetry.
unit : field PIPE model=INTEGER PIPE chain=field? PIPE base=field PIPE number=INTEGER
       (PIPE field? (PIPE field? (PIPE insertion=field? (PIPE field?)?)?)?)? ;

field : INTEGER | TEXT ;

PIPE : '|' ;
TAB : '\t' ;
NEWLINE : '\r'? '\n' ;
INTEGER : '-'? [0-9]+ ;
TEXT : ~[| \t\r\n]+ ;
SPACE : ' '+ -> skip ;
