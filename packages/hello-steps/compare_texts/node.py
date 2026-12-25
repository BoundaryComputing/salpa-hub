"""Compare Texts: says whether two texts are the same.

Python's standard library alone, so the app runs it in its own process and builds nothing.
"""

import hashlib
import os

from bocoflow_core.node import Node, NodeException, NodeResult, upstream
from bocoflow_core.parameters import FileParameterEdit, FolderParameter
from bocoflow_core.stream_logger import stream_log

#: What `salpa smoke` runs this step with.
DEMO_CONFIG = {"text_file": "demo_data/shifted.txt", "original_file": "demo_data/message.txt"}


def read_text(path):
    """What a text file holds, every line end as one, or in a sentence why it cannot be read."""
    if not os.path.isfile(path):
        raise ValueError(
            f"There is no file {path}. Choose one that is there, or link the step that writes it "
            "and run that step first."
        )
    try:
        with open(path, encoding="utf-8-sig") as file:
            return file.read()
    except UnicodeDecodeError:
        raise ValueError(
            f"{os.path.basename(path)} is not plain text in UTF-8. Save it as plain text, UTF-8, "
            "and choose it again."
        )


def same_file(one, other):
    """Whether two paths lead to one file, however each is written."""
    return os.path.exists(one) and os.path.exists(other) and os.path.samefile(one, other)


def verdict_on(text, original):
    """(whether the two are the same, that in a sentence)."""
    if text == original:
        return True, "The two texts are the same."
    same = os.path.commonprefix([text, original])
    return False, f"The two texts differ, first at character {len(same) + 1}."


class CompareTexts(Node):
    """Writes whether two texts are the same, and both of them, into report.txt."""

    OPTIONS = {
        "text_file": FileParameterEdit(
            "Text File",
            default="",
            optional=True,
            docstring="The text to check. Leave it empty to take the text of a previous step.",
        ),
        "original_file": FileParameterEdit(
            "Original File",
            default="",
            optional=True,
            docstring="The text it should be the same as. Leave it empty to take the text of a "
            "previous step.",
        ),
        "output_dir": FolderParameter(
            "Output Directory",
            default="",
            optional=True,
            docstring="The folder report.txt is written into. Leave it empty and the step makes one of "
            "its own in the workflow's folder.",
        ),
    }

    def execute(self, predecessor_data, flow_vars):
        try:
            chosen = [flow_vars[name].get_value() for name in ("original_file", "text_file")]
            chosen = [self.resolve_path(file) if file else "" for file in chosen]
            for file in filter(None, chosen):
                read_text(file)  # a chosen file that cannot be read is said before any is counted
            linked = [upstream([data], "text_file") for data in predecessor_data or []]
            linked = [self.resolve_path(file) for file in linked if file]
            linked = [file for file in linked if not any(same_file(file, other) for other in chosen)]
            missing = chosen.count("")
            if missing and len(linked) != missing:
                raise ValueError(
                    f"This step compares two texts and has {2 - missing + len(linked)}. Set Text File "
                    "and Original File, or link two steps that each write a text, and run those "
                    "steps first."
                )
            files = [file or linked.pop(0) for file in chosen]
            if same_file(*files):
                raise ValueError(
                    f"Both texts are one file, {files[0]}. Choose another for one of them, or give "
                    "each step an Output Directory of its own."
                )
            original, text = (read_text(file).rstrip("\n") for file in files)
            same, verdict = verdict_on(text, original)

            # a folder of this step's own: no two steps share an id, and hashed it is a plain name
            own = f"rel:compare-texts-{hashlib.sha256(self.node_id.encode()).hexdigest()[:8]}"
            folder = self.resolve_path(flow_vars["output_dir"].get_value() or own)
            if os.path.isfile(folder):
                raise ValueError("Output Directory names a file. Give it the name of a folder.")
            os.makedirs(folder, exist_ok=True)
            path = os.path.join(folder, "report.txt")
            if any(same_file(path, file) for file in files):
                raise ValueError(
                    "This step would write over a text it reads. Give it an Output Directory of "
                    "its own."
                )
            with open(path, "w", encoding="utf-8", newline="\n") as file:
                file.write(f"{verdict}\n")
                file.write(f"\nOriginal File, {os.path.basename(files[0])}:\n{original}\n")
                file.write(f"\nText File, {os.path.basename(files[1])}:\n{text}\n")

            result = NodeResult()
            result.data = {"report_file": self.format_output_path(path), "same": same}
            result.files["output"] = {"report": self.format_output_path(path)}
            result.success = True
            result.message = verdict
            stream_log(result.message, node_id=self.node_id, progress=100)
            return result.to_json()
        except Exception as error:
            raise NodeException("compare-texts", str(error))
