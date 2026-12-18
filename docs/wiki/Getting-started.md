## Prerequisites
 
- **Java 21** (LTS) or later
- **Maven 3.8+**
---
 
## Dependencies
 
The libraries that RNA2DUnifier needs are declared in its `pom.xml` and reach your project as transitive Maven dependencies: there is nothing to add by hand.
 
| Library | Version | Used for |
|---------|---------|----------|
| ANTLR 4 runtime (`org.antlr:antlr4-runtime`) | 4.13.2 | The parsers of the tool outputs |
| SLF4J API (`org.slf4j:slf4j-api`) | 2.0.17 | Logging façade |
| Logback Classic (`ch.qos.logback:logback-classic`) | 1.5.32 | Logging backend (see [[Logging]]) |
| Jackson Databind (`com.fasterxml.jackson.core:jackson-databind`) | 2.22.3 | JSON export |
| BioJava Structure (`org.biojava:biojava-structure`) | 6.0.0 | Reading of the reference structure (mmCIF and PDB) |
 
BioJava brings its own dependencies as well. All together the runtime dependencies are 32 jar files, about 14 MB (measured with `mvn dependency:build-classpath`, without the RNA2DUnifier jar).
 
- BioJava reads the reference structure **offline**: no definition of the chemical components is downloaded while a file is read.
- BioJava 6.0.0 declares Log4j 2 (`log4j-core`, `log4j-api` and the `log4j-slf4j-impl` binding). These modules are excluded in the `pom.xml`, because the library logs with SLF4J and Logback only.
- The network is needed **only** for the methods that take a PDB ID (`process`, `processToFile` and `parse`), which download the mmCIF file from RCSB. Every other method works offline, including the reading of a local reference file.
- JUnit 5 and `json-schema-validator` are used only to test the project and are not transitive.
---
 
## Build
 
Clone the repository and build with Maven:
 
```bash
git clone <repository-url>
cd RNA2DUnifier
mvn clean install
```
 
To skip tests during the build:
 
```bash
mvn clean install -DskipTests
```
 
The compiled JAR will be placed in `target/rna2d-unifier-0.0.1.jar`.
 
---
 
## Add as Dependency
 
After installing locally, add the following to your project's `pom.xml`:
 
```xml
<dependency>
    <groupId>it.unicam.cs.bdslab</groupId>
    <artifactId>rna2d-unifier</artifactId>
    <version>0.0.1</version>
</dependency>
```
 
---
 
← [[Home]] | Next: [[Quick Start]] →
