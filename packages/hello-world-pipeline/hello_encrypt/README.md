# Hello Encrypt

Encrypts a plaintext message using a Caesar cipher and writes the ciphertext to a file.

Part of the [hello-world-pipeline](../README.md) package.

## What it Does

1. Takes a user-provided message (default: "Hello from Salpa!")
2. Applies a Caesar cipher with a configurable shift (default: 3)
3. Writes the encrypted message to `{case_name}_encrypted.txt`, as one line of text

## Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| Case Name | String | `secret` | Identifier for output files; passed to downstream nodes |
| Message | String | `Hello from Salpa!` | The plaintext message to encrypt |
| Cipher Shift | Integer | `3` | Number of positions to shift each letter (1-25) |
| Output Directory | Folder | `rel:./` | Where to write the encrypted file |

## Output

**File**: `{case_name}_encrypted.txt`

```
Khoor iurp Vdosd!
```

**Predecessor data** passed to downstream nodes:

```json
{ "case_name": "demo", "output_file": "rel:demo_encrypted.txt", "encrypt_shift": 3 }
```

`encrypt_shift` is the shift this node used. The encrypted file does not hold it, so it is handed
down: Hello Decrypt passes it on, and Hello Reveal needs it to say whether the message came back.

## Caesar Cipher

Each letter from A to Z, in either case, is shifted forward by `shift` positions in the alphabet, wrapping around from Z to A. Every other character is unchanged: digits, spaces, punctuation, and the letters of other alphabets (`é`, `你`). That is what lets Hello Decrypt give any message back with the same shift.

Example with shift=3: `A→D`, `B→E`, `H→K`, `e→h`, `l→o`

The file is written as UTF-8 on every platform.
