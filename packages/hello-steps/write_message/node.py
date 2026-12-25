"""Write Message: puts a message into a text file, for the next steps to read.

Python's standard library alone, so the app runs it in its own process and builds nothing.
"""

import hashlib
import os

from bocoflow_core.node import Node, NodeException, NodeResult
from bocoflow_core.parameters import FolderParameter, StringParameter
from bocoflow_core.stream_logger import stream_log

#: What `salpa smoke` runs this step with.
DEMO_CONFIG = {"message": "Hello from Salpa!"}


class WriteMessage(Node):
    """Writes a message into message.txt."""

    OPTIONS = {
        "message": StringParameter(
            "Message",
            default="Hello from Salpa!",
            docstring="The message to write, one line of text.",
        ),
        "output_dir": FolderParameter(
            "Output Directory",
            default="",
            optional=True,
            docstring="The folder message.txt is written into. Leave it empty and the step makes one of "
            "its own in the workflow's folder.",
        ),
    }

    def execute(self, predecessor_data, flow_vars):
        try:
            message = flow_vars["message"].get_value()
            if not message or not message.strip():
                raise ValueError("The message is empty. Set Message to the text to write.")

            # a folder of this step's own: no two steps share an id, and hashed it is a plain name
            own = f"rel:write-message-{hashlib.sha256(self.node_id.encode()).hexdigest()[:8]}"
            folder = self.resolve_path(flow_vars["output_dir"].get_value() or own)
            if os.path.isfile(folder):
                raise ValueError("Output Directory names a file. Give it the name of a folder.")
            os.makedirs(folder, exist_ok=True)
            path = os.path.join(folder, "message.txt")
            with open(path, "w", encoding="utf-8", newline="\n") as file:
                file.write(message + "\n")

            result = NodeResult()
            result.data = {"text_file": self.format_output_path(path)}
            result.files["output"] = {"message": self.format_output_path(path)}
            result.success = True
            result.message = f"Wrote: {message}"
            stream_log(result.message, node_id=self.node_id, progress=100)
            return result.to_json()
        except Exception as error:
            raise NodeException("write-message", str(error))
