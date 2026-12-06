# Auto-Detection of Tool Type
 
When no `ToolType` is provided, `RnaUnifier` delegates to `ParserFactory.detectTool()`. This method peeks at the first 4 096 bytes of the stream and applies the following heuristics in priority order. The same detection is used by the methods with a reference (`process`, `processLocal`, `parse`, `parseLocal`) when the `ToolType` is omitted:
 
| Priority | Signal | Detected tool |
|----------|--------|---------------|
| 1 | Contains `BEGIN_base-pair` | `RNAVIEW` |
| 2 | Contains `Residue conformations` | `MCANNOTATE` |
| 3 | Contains `>` **and** `seq ` | `RNAPOLIS` |
| 4 | Contains `# sequence `, or a line that starts with `# residue-map ` | `BARNABA` |
| 5 | JSON (content starting with `{` or `[`) with key `"annotations"` | `FR3D` |
| 6 | JSON (content starting with `{` or `[`) with key `"pairs"` | `X3DNA` |
| 7 | Lines with `?` separator and `W:WC`-style tokens | `BPNET` |
| 8 | The first line that is not blank is a unit id (five or more fields separated by `\|`, the fifth an integer) followed by a TAB | `FR3D` (text format) |

An initial UTF-8 byte order mark is ignored. A line that starts with `# residue-map ` makes a Barnaba file recognisable also when the `# sequence ` line is after the first 4 096 bytes, which happens when the residue map is long. A Barnaba file without a map is recognised by its `# sequence ` line when that line is in the first 4 096 bytes.
 
If no signature matches, an `IllegalArgumentException` is thrown.
 
---
 
## Stream Requirements
 
The `InputStream` passed directly to `ParserFactory.detectTool` **must support `mark()`/`reset()`**. A `BufferedInputStream` always satisfies this requirement.
 
If you are passing a raw `FileInputStream`, wrap it first:
 
```java
try (BufferedInputStream bis = new BufferedInputStream(new FileInputStream(myFile))) {
    ToolType tool = ParserFactory.detectTool(bis);
}
```
 
> **Note:** the auto-detecting methods of `RnaUnifier` (for instance `process(File, OutputFormat)` and `process(InputStream, OutputFormat)`) wrap the input in a `BufferedInputStream` themselves, so you do not need to do this manually when you use the facade.
 
---
 
← [[Output Formats]] | Next: [[Logging]] →
 
