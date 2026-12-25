"""Shift Letters: moves every letter of a text along the alphabet (a Caesar cipher).

A shift of 3 encrypts as Caesar did, and -3 takes it back: one step does both.
Python's standard library alone, so the app runs it in its own process and builds nothing.
"""

import hashlib
import os

from bocoflow_core.node import Node, NodeException, NodeResult, upstream
from bocoflow_core.parameters import FileParameterEdit, FolderParameter, IntegerParameter
from bocoflow_core.stream_logger import stream_log

#: What `salpa smoke` runs this step with.
DEMO_CONFIG = {"text_file": "demo_data/message.txt", "shift": 3}


def read_text(path):
    """What a text file holds, line ends and all, or in a sentence why it cannot be read."""
    if not os.path.isfile(path):
        raise ValueError(
            f"There is no file {path}. Choose one that is there, or link the step that writes it "
            "and run that step first."
        )
    try:
        with open(path, encoding="utf-8-sig", newline="") as file:
            return file.read()
    except UnicodeDecodeError:
        raise ValueError(
            f"{os.path.basename(path)} is not plain text in UTF-8. Save it as plain text, UTF-8, "
            "and choose it again."
        )


def shift_letters(text, places):
    """A-Z and a-z move `places` along the alphabet, round from Z to A; the rest stays as it is."""
    moved = []
    for char in text:
        if char.isascii() and char.isalpha():
            first = ord("A") if char.isupper() else ord("a")
            char = chr((ord(char) - first + places) % 26 + first)
        moved.append(char)
    return "".join(moved)


class ShiftLetters(Node):
    """Writes a text with its letters shifted into shifted.txt."""

    OPTIONS = {
        "text_file": FileParameterEdit(
            "Text File",
            default="",
            optional=True,
            docstring="The text to shift. Leave it empty to take the text of the previous step.",
        ),
        "shift": IntegerParameter(
            "Shift",
            default=3,
            docstring="How many places each letter moves along the alphabet: 3 turns A into D. "
            "The same number with a minus sign moves it back.",
        ),
        "output_dir": FolderParameter(
            "Output Directory",
            default="",
            optional=True,
            docstring="The folder shifted.txt is written into. Leave it empty and the step makes one of "
            "its own in the workflow's folder.",
        ),
    }

    def execute(self, predecessor_data, flow_vars):
        try:
            linked = [upstream([data], "text_file") for data in predecessor_data or []]
            linked = [file for file in linked if file]
            text_file = flow_vars["text_file"].get_value()
            if not text_file and len(linked) != 1:
                raise ValueError(
                    f"This step shifts one text and has {len(linked)}. Set Text File, or link one step "
                    "that writes a text, and run that step first."
                )
            source = self.resolve_path(text_file or linked[0])
            text = read_text(source)
            places = str(flow_vars["shift"].get_value())
            if not places.removeprefix("-").isdecimal():
                raise ValueError("Shift is a whole number, such as 3 or -3.")

            # a folder of this step's own: no two steps share an id, and hashed it is a plain name
            own = f"rel:shift-letters-{hashlib.sha256(self.node_id.encode()).hexdigest()[:8]}"
            folder = self.resolve_path(flow_vars["output_dir"].get_value() or own)
            if os.path.isfile(folder):
                raise ValueError("Output Directory names a file. Give it the name of a folder.")
            os.makedirs(folder, exist_ok=True)
            path = os.path.join(folder, "shifted.txt")
            if os.path.exists(path) and os.path.samefile(path, source):
                raise ValueError(
                    "This step would write over the text it reads. Give it an Output Directory "
                    "of its own."
                )
            shifted = shift_letters(text, int(places))
            with open(path, "w", encoding="utf-8", newline="") as file:
                file.write(shifted)

            result = NodeResult()
            result.data = {"text_file": self.format_output_path(path)}
            result.files["output"] = {"shifted": self.format_output_path(path)}
            result.success = True
            result.message = f"Shifted by {places}: {shifted.strip()[:200]}"
            stream_log(result.message, node_id=self.node_id, progress=100)
            return result.to_json()
        except Exception as error:
            raise NodeException("shift-letters", str(error))
