# Hello Reveal

Reads both the encrypted and decrypted files, generates a visual comparison report, and says whether
the message came back.

Part of the [hello-world-pipeline](../README.md) package.

## What it Does

1. Receives `case_name` from the upstream node (Hello Decrypt), and the shift the message was
   encrypted with (`encrypt_shift`) when Hello Encrypt handed it down
2. Reads both `{case_name}_encrypted.txt` and `{case_name}_decrypted.txt`
3. Works out the shift Hello Decrypt used, from the two files
4. Generates a formatted report in one of two styles, with its verdict
5. Writes the report to `{case_name}_reveal.txt`

## Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| Case Name | String | *(from predecessor)* | Used to locate the encrypted/decrypted files |
| Input Directory | Folder | `rel:./` | Where to find both input files |
| Output Directory | Folder | `rel:./` | Where to write the report |
| Report Style | Select | `detailed` | `box` for compact summary, `detailed` for character mapping |

## Verification

The two files show the shift Hello Decrypt used: it is the one shift that turns the decrypted text
back into the encrypted one. The message came back when that is also the shift it was encrypted
with, which Hello Encrypt hands down, and only then: the cipher moves A-Z and a-z alone, so the same
shift back always returns the message. (Spaces at either end of the message are not kept: Hello
Decrypt trims what it reads.)

| The report says | When |
|-----------------|------|
| `Verification: PASS` | Hello Encrypt and Hello Decrypt used the same shift, whatever it is: the decrypted file holds the message |
| `Verification: FAIL`, and the Cipher line names both shifts | The two shifts differ, so the decrypted text is not the message |
| `Verification: FAIL`, `Caesar (no single shift fits)` | The two files are not from the same run: one was replaced or edited |
| `Verification: PASS`, `Caesar (no A-Z letters to shift)` | The message has no letter from A to Z, so the cipher changed nothing |

Run on two files alone, with no shift handed down, the node can only check that the files fit one
shift. It then passes them and says what it could not compare.

The shift travels in the steps' results, so after changing a step run the ones after it too (Execute
All does): a report made from an older result compares the older shift.

Try it: give Hello Decrypt a different Cipher Shift from Hello Encrypt's and run again. The report's
last lines become:

```

  Verification: FAIL
    The two shifts differ: the message did not come back.
==================================================
```

## Report Styles

### `detailed` (default)

Includes character-by-character mapping and statistics:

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

### `box`

Compact framed summary. `Match` is the verdict, `YES` or `NO`, with the same reason under it as the
detailed report gives.

```
+==========================================+
|         SECRET MESSAGE REVEALED          |
+------------------------------------------+
|  Case:       demo                        |
|  Cipher:     Caesar (shift=3)            |
|  Encrypted:  Khoor iurp Vdosd!           |
|  Decrypted:  Hello from Salpa!           |
|  Match:      YES                         |
|  Time:       2026-12-14 20:30:00         |
+==========================================+
```
