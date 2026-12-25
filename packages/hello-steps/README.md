# Hello Steps

Three small text steps to build a first workflow of your own from.

| Step | Reads | Writes |
|---|---|---|
| **Write Message** | nothing: you type the message | `message.txt` |
| **Shift Letters** | one text file | `shifted.txt`: the text with its letters moved along the alphabet |
| **Compare Texts** | two text files | `report.txt`: whether the two texts are the same |

There is nothing to build: the steps use Python's standard library alone, on every platform, and each
takes a moment to run.

The Hello World Pipeline package is a finished workflow to open and run. These steps come without one:
they are for putting together yourself. The two do not mix, since the pipeline's steps hand their files
on in a way of their own.

## Build one

1. Put **Write Message** on the canvas and type a message in the letters A to Z.
2. Add **Shift Letters** and link Write Message to it. A shift of 3 is the cipher Caesar used: A becomes
   D, B becomes E.
3. Add a second **Shift Letters**, linked from the first, with a shift of -3.
4. Add **Compare Texts** and link two steps to it: Write Message and the second Shift Letters.
5. Run it, then open the Results tab of Compare Texts. Its report says that the two texts are the same.
   Change one of the shifts and run it again: now it says where they differ.

## What a step reads and writes

A step takes the text of the step linked to it. Choose a file in its settings and it takes that file
instead. Compare Texts takes two texts: from two links, from two files, or one from each.

Link the steps even where you choose a file that one of them writes. The links set the order the steps
run in, and make a step run again when one before it has changed. Salpa does not look inside a file you
chose, so after editing it, turn on Force to Run for the step that reads it.

A step never changes the file it reads. The file it writes always has the same name, and goes into a
folder of the step's own inside the workflow's folder, so no step of a workflow replaces what another
wrote. Keep each workflow in a folder of its own: the steps of a copy use the same folders as the first.

Set Output Directory to choose the folder yourself, a different one for each step. With `rel:back`, a
Shift Letters writes `back/shifted.txt` in the workflow's folder, in place of a file of that name already
there, and a later step can be given that file by name before anything has run.

## The settings

| Step | Setting | |
|---|---|---|
| Write Message | Message | one line of text |
| Shift Letters | Text File | the text to shift |
| | Shift | how many places each letter moves; a minus sign moves it back |
| Compare Texts | Text File | the text to check |
| | Original File | the text it should be the same as |
| all three | Output Directory | the folder the file is written into; empty, the step makes one of its own |

Only the letters A to Z move, in capitals or small, and Z is followed by A. Everything else stays as it
is: spaces, digits, punctuation and the letters of other alphabets. That is why a shift can always be
taken back.

Two texts are the same when every character is. How their lines end, and empty lines at the very end, do
not count.

Files are read and written as plain text in UTF-8. In TextEdit on a Mac, choose Make Plain Text before
you save.
