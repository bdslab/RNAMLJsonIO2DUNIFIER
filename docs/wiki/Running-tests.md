# Running Tests
 
Test resources (sample files for all seven tools) are located in `src/test/resources/rna-output/`; the mmCIF and PDB reference structures used by the tests with a reference are in `src/test/resources/mmcif/`. The tests do not need network access to RCSB.
 
## Run all tests
 
```bash
mvn test
```
 
## Run a specific test class
 
```bash
mvn test -Dtest=BarnabaParserTest
```
 
## Run integration tests only
 
```bash
mvn test -Dtest=ParserIntegrationTest,RnaUnifierIntegrationTest,RnaUnifierReferenceTest
```
 
---
 
← [[Error Handling]] | Next: [[Advanced Usage]] →
 
