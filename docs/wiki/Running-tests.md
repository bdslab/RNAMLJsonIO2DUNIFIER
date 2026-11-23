# Running Tests
 
Test resources (sample files for all seven tools) are located in `src/test/resources/rna-output/`.
 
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
mvn test -Dtest=ParserIntegrationTest,RnaUnifierIntegrationTest
```
 
---
 
← [[Error Handling]] | Next: [[Advanced Usage]] →
 
