# Logging
 
RNA2DUnifier uses **SLF4J** as its logging façade, backed at runtime by **Logback** (included as a compile-scope dependency). All listener classes emit structured log messages during parsing.
 
---
 
## Log Levels
 
| Level | When it appears |
|-------|----------------|
| `TRACE` | Fine-grained mapping of individual residues to zero-based indices. |
| `DEBUG` | Entry/exit of parse sections (residue block, stacking lines, pair lines). |
| `INFO` | Summary messages at the end of parsing (sequence length, total pairs counted). |
| `WARN` | Non-fatal anomalies: malformed tokens, skipped uncommon residues, residue number gaps, unrecognised bond strings, pairs whose residues cannot be resolved, pairs discarded by the alignment to a reference (residue of another chain, not in the reference, without coordinates, with an ambiguous number, or at a position or with a number that is not the one of the reference), pairs discarded by a parser (FR3D JSON without `seq_id1`, `seq_id2` or `bp`, x3dna-DSSR without `LW`, RNAview with a residue number below 1, bpnet with a serial number outside the sequence), the lines of FR3D text of a family that is not one of the 12 Leontis-Westhof families (one message for each family), canonical pairs discarded because a position already has a partner, an mmCIF chain without `_entity_poly_seq` used as a PDB file, a canonical sequence of the entity that is not used because its length differs from the chain, or that differs from the parent of `_pdbx_struct_mod_residue`. |
 
---
 
## Configuring Logback
 
Place a `logback.xml` (or `logback-test.xml` for tests) on the classpath. Example — route all RNA2DUnifier logs to the console at `INFO` level:
 
```xml
<configuration>
 
    <appender name="CONSOLE" class="ch.qos.logback.core.ConsoleAppender">
        <encoder>
            <pattern>%d{HH:mm:ss.SSS} [%thread] %-5level %logger{36} – %msg%n</pattern>
        </encoder>
    </appender>
 
    <!-- Set the level for all RNA2DUnifier parsers -->
    <logger name="it.unicam.cs.bdslab.rna2dunifier" level="INFO"/>
 
    <root level="WARN">
        <appender-ref ref="CONSOLE"/>
    </root>
 
</configuration>
```
 
To enable detailed `TRACE` output for a specific parser (e.g., mc-annotate):
 
```xml
<logger name="it.unicam.cs.bdslab.rna2dunifier.listeners.mcAnnotate" level="TRACE"/>
```
 
---
 
## BioJava Logging
 
The library does not ship a `logback.xml`. Without a configuration file Logback logs everything from `DEBUG` up to the console, and BioJava, which reads the reference structure, is very verbose at that level: about 640 `DEBUG` lines for a single chain. When you use a reference, set the level of `org.biojava` to `WARN`:
 
```xml
<configuration>
 
    <appender name="CONSOLE" class="ch.qos.logback.core.ConsoleAppender">
        <encoder>
            <pattern>%d{HH:mm:ss.SSS} [%thread] %-5level %logger{36} - %msg%n</pattern>
        </encoder>
    </appender>
 
    <!-- BioJava reads the reference structure: at DEBUG it writes hundreds of lines -->
    <logger name="org.biojava" level="WARN"/>
    <logger name="it.unicam.cs.bdslab.rna2dunifier" level="INFO"/>
 
    <root level="WARN">
        <appender-ref ref="CONSOLE"/>
    </root>
 
</configuration>
```
 
---
 
## Using a Different Backend
 
Because RNA2DUnifier depends only on `slf4j-api`, you can replace Logback with any SLF4J-compatible implementation. If your project already uses Log4j 2, add the `log4j-slf4j2-impl` bridge and exclude `logback-classic`:
 
```xml
<dependency>
    <groupId>it.unicam.cs.bdslab</groupId>
    <artifactId>rna2d-unifier</artifactId>
    <version>0.0.1</version>
    <exclusions>
        <exclusion>
            <groupId>ch.qos.logback</groupId>
            <artifactId>logback-classic</artifactId>
        </exclusion>
    </exclusions>
</dependency>
```
 
---
 
## Silencing All Logs
 
To suppress all RNA2DUnifier output programmatically (no configuration file needed):
 
```java
import ch.qos.logback.classic.Level;
import ch.qos.logback.classic.Logger;
import org.slf4j.LoggerFactory;
 
Logger unifierLogger = (Logger) LoggerFactory.getLogger("it.unicam.cs.bdslab.rna2dunifier");
unifierLogger.setLevel(Level.OFF);
 
// and the BioJava messages written while a reference is read
Logger biojavaLogger = (Logger) LoggerFactory.getLogger("org.biojava");
biojavaLogger.setLevel(Level.OFF);
```
 
---
 
← [[Auto-Detection]] | Next: [[Error Handling]] →
 
