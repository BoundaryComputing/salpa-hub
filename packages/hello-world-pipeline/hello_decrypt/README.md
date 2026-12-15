# Hello Decrypt

Reads a Caesar-cipher encrypted file and writes the decrypted plaintext to a new file.

Part of the [hello-world-pipeline](../README.md) package.

## What it Does

1. Receives `case_name` from the upstream node (Hello Encrypt)
2. Reads `{case_name}_encrypted.txt`
3. Reverses the Caesar cipher with the configured shift: only A-Z and a-z move, as in Hello Encrypt
4. Writes the plaintext to `{case_name}_decrypted.txt`, as one line of text

## Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| Case Name | String | *(from predecessor)* | Used to locate the encrypted file |
| Cipher Shift | Integer | `3` | Must match the encryption shift to correctly decode |
| Input Directory | Folder | `rel:./` | Where to find the encrypted file |
| Output Directory | Folder | `rel:./` | Where to write the decrypted file |

## Output

**File**: `{case_name}_decrypted.txt`

```
Hello from Salpa!
```

**Predecessor data** passed to downstream nodes:

```json
{ "case_name": "demo", "output_file": "rel:demo_decrypted.txt", "encrypt_shift": 3 }
```

`encrypt_shift` is not this node's own shift: it is the shift the message was encrypted with, passed
on as Hello Encrypt handed it down, so that Hello Reveal can compare the two. When the node before
this one hands none down, none is passed on.

## Error Handling

- If the encrypted file is not found, the node raises a clear error with the expected file path and a hint to check that Hello Encrypt ran first
- If the encrypted file is empty, a descriptive error is raised

Both files are read and written as UTF-8 on every platform.
