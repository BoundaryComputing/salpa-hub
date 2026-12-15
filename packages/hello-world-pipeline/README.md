# Hello World Pipeline

A 3-node workflow that encrypts, decrypts, and reveals a secret message using a Caesar cipher. This is the simplest multi-node pipeline in Salpa — designed to teach you how workflows work without any external dependencies.

## What You'll Learn

- **Connecting nodes** — wire output ports to input ports on the canvas
- **Data flow** — how `case_name` and the encryption shift pass from node to node via predecessor data
- **File-based communication** — each node reads/writes files in a shared working directory
- **Node configuration** — each node has its own independently configurable parameters
- **Sequential execution** — nodes run in topological order, waiting for predecessors

## The Pipeline

```
[Hello Encrypt] ──→ [Hello Decrypt] ──→ [Hello Reveal]
```

| Step | Node | What it does |
|------|------|-------------|
| 1 | **Hello Encrypt** | Takes your message, encrypts it with a Caesar cipher, writes `{case}_encrypted.txt` |
| 2 | **Hello Decrypt** | Reads the encrypted file, reverses the cipher, writes `{case}_decrypted.txt` |
| 3 | **Hello Reveal** | Reads both files, generates a visual comparison report in `{case}_reveal.txt`, and says whether the message came back |

## Quick Start

### Option A: Load from Template (recommended)

1. Open the **Load Workflow** dialog in the Salpa canvas
2. Switch to the **Templates** tab
3. Find **"Hello World Pipeline"** and click **Load**
4. All three nodes are pre-wired and configured — just click **Execute All**

The bundled workflow template (`workflows/hello-world-pipeline.json`) sets up the full pipeline with sensible defaults.

### Option B: Build Manually

1. **Create a new workflow** in the Salpa canvas
2. **Add the three nodes** from the node palette (search "hello")
3. **Connect them** in order: Encrypt → Decrypt → Reveal
4. **Configure** each node:
   - Set all `Output Directory` / `Input Directory` fields to `rel:./` (the workflow's working folder)
   - On the Encrypt node, set your `Message` (e.g., "Hello from Salpa!") and `Cipher Shift` (default: 3)
   - On the Decrypt node, set the same `Cipher Shift` value
   - Set a `Case Name` on the first node (e.g., "demo") — it will flow to downstream nodes automatically
5. **Execute** the workflow — click Execute on each node in order, or use Execute All

## Output Files

After execution, your working directory will contain:

```
demo_encrypted.txt    ← The encrypted message, one line
demo_decrypted.txt    ← The recovered message, one line
demo_reveal.txt       ← Visual comparison report, with its verdict
```

### Example Report (detailed style)

```
==================================================
  SECRET MESSAGE REVEALED
==================================================

  Case:    demo
  Cipher:  Caesar (shift=3)
  Time:    2026-12-14 20:30:00

--------------------------------------------------
  Encrypted:  Khoor iurp Vdosd!
  Decrypted:  Hello from Salpa!

--------------------------------------------------
  CHARACTER MAPPING:

    Encrypted:  Khoor iurp Vdosd!
                ||||| |||| |||||
    Decrypted:  Hello from Salpa!

--------------------------------------------------
  STATISTICS:
    Total characters:   17
    Alphabetic:         14
    Shifted:            14
    Unchanged:          3

  Verification: PASS
==================================================
```

### What the report checks

`Verification: PASS` means the message came back: Hello Decrypt used the shift Hello Encrypt used,
whatever that shift is. Change the Cipher Shift on one of the two and run again, and the report reads
`Verification: FAIL` and names both shifts. See [Hello Reveal](hello_reveal/README.md#verification).

## Node Parameters

### Hello Encrypt

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| Case Name | String | `secret` | Identifier for output files; passed to downstream nodes |
| Message | String | `Hello from Salpa!` | The plaintext message to encrypt |
| Cipher Shift | Integer | `3` | Caesar cipher shift (1-25) |
| Output Directory | Folder | `rel:./` | Where to write the encrypted file |

### Hello Decrypt

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| Case Name | String | *(from predecessor)* | Used to locate the encrypted file |
| Cipher Shift | Integer | `3` | Must match the encryption shift |
| Input Directory | Folder | `rel:./` | Where to find the encrypted file |
| Output Directory | Folder | `rel:./` | Where to write the decrypted file |

### Hello Reveal

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| Case Name | String | *(from predecessor)* | Used to locate both files |
| Input Directory | Folder | `rel:./` | Where to find encrypted + decrypted files |
| Output Directory | Folder | `rel:./` | Where to write the report |
| Report Style | Select | `detailed` | `box` (compact) or `detailed` (with character mapping) |

## How Data Flows

Two things pass between nodes via Salpa's predecessor data mechanism: `case_name`, and the shift the message was encrypted with (`encrypt_shift`), which Hello Encrypt hands down, Hello Decrypt passes on, and Hello Reveal compares with the shift the two files fit. All other parameters are configured independently on each node.

```
Encrypt                    Decrypt                    Reveal
┌──────────────────┐      ┌──────────────────┐      ┌──────────────────┐
│ case_name: "demo"│─────→│ case_name: "demo"│─────→│ case_name: "demo"│
│ message: "Hello" │      │ shift: 3         │      │ report: detailed │
│ shift: 3         │      │ input: rel:./    │      │ input: rel:./    │
│ output: rel:./   │      │ output: rel:./   │      │ output: rel:./   │
└──────────────────┘      └──────────────────┘      └──────────────────┘
        │                         │                         │
        ▼                         ▼                         ▼
  demo_encrypted.txt       demo_decrypted.txt        demo_reveal.txt
```

## Technical Details

- **No external dependencies** — pure Python stdlib
- **Execution strategy**: IN_PROCESS (no pixi.toml, no environment isolation needed)
- **Cross-platform**: Works on Linux, macOS, and Windows; every file is UTF-8 on each
- **Caesar cipher**: A simple substitution cipher that shifts each letter from A to Z, in either case, by a fixed number of positions in the alphabet. Every other character (spaces, punctuation, numbers, and the letters of other alphabets such as `é` or `你`) is preserved unchanged, so the same shift back always returns the message.

## Package Info

- **Package**: `hello-world-pipeline`
- **Version**: 1.0.5
- **License**: MIT
- **Author**: BoundaryComputing
