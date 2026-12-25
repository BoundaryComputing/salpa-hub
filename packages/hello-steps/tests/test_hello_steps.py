"""The three steps, run as the app runs them: settings first, then what a linked step made.

Run in this folder's package: python -m pytest tests   (needs bocoflow-core-sdk and pytest)
"""

import importlib.util
import json
import os
import re
import tomllib
import uuid
from pathlib import Path

import pytest
from bocoflow_core.context import WorkflowContext
from bocoflow_core.node import NodeException

PACKAGE = Path(__file__).resolve().parents[1]
MESSAGE = "Hello from Salpa!"
AWKWARD = "Zebra, zoo & Café 42: 你好\r\nsecond line\n\n"


class Setting:
    def __init__(self, value):
        self.value = value

    def get_value(self):
        return self.value


def step(folder, cls):
    spec = importlib.util.spec_from_file_location(
        f"hello_steps_{folder}", PACKAGE / folder / "node.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return getattr(module, cls)


STEPS = {
    "write": step("write_message", "WriteMessage"),
    "shift": step("shift_letters", "ShiftLetters"),
    "compare": step("compare_texts", "CompareTexts"),
}


@pytest.fixture(autouse=True)
def folder(tmp_path, monkeypatch):
    """A workflow's folder: what `rel:` stands for."""
    context = WorkflowContext.get_instance()
    monkeypatch.setattr(context, "working_path", str(tmp_path), raising=False)
    monkeypatch.chdir(tmp_path)
    return tmp_path


def run(which, linked=None, step_id=None, **settings):
    """A step's result data, with every setting left out at its default; a new step without an id."""
    cls = STEPS[which]
    given = {
        name: Setting(settings.pop(name, option.default)) for name, option in cls.OPTIONS.items()
    }
    assert not settings, f"{which} has no setting {settings}"
    result = json.loads(cls({"node_id": step_id or str(uuid.uuid4())}).execute(linked, given))
    assert result["success"] is True
    # the one file it wrote, which the app's Results tab lists, and which holds what the step says of it
    wrote = next(iter(result["data"].values()))
    assert list(result["files"]["output"].values()) == [wrote]
    assert result["message"].split(": ", 1)[-1] in text(wrote)
    return result["data"]


def text(named):
    """What a file holds, line ends and all, by the name a step's result gives it."""
    return Path(named.removeprefix("rel:")).read_bytes().decode("utf-8")


def test_each_step_writes_one_file_always_under_the_same_name():
    wrote = run("write", message=MESSAGE, output_dir="rel:01-write")
    shifted = run("shift", text_file=wrote["text_file"], output_dir="rel:02-shift")
    report = run(
        "compare",
        text_file=shifted["text_file"],
        original_file=wrote["text_file"],
        output_dir="rel:03-compare",
    )
    # as paths, not as text: on Windows the public SDK writes them with a backslash, and the app with a slash
    assert Path(wrote["text_file"]) == Path("rel:01-write/message.txt")
    assert Path(shifted["text_file"]) == Path("rel:02-shift/shifted.txt")
    assert Path(report["report_file"]) == Path("rel:03-compare/report.txt")
    assert set(wrote) == set(shifted) == {"text_file"}
    assert set(report) == {"report_file", "same"} and report["same"] is False
    assert text(wrote["text_file"]) == "Hello from Salpa!\n"
    assert text(shifted["text_file"]) == "Khoor iurp Vdosd!\n"


def test_steps_left_to_themselves_never_replace_each_others_files(folder):
    one, two = run("write", message="one"), run("write", message="two")
    shifts = [run("shift", [one])]
    for places in (5, -8):
        shifts.append(run("shift", [shifts[-1]], shift=places))
    differ, same = run("compare", [one, two]), run("compare", [one, shifts[-1]])
    held = [text(made["text_file"]) for made in (one, two, *shifts)]
    assert held == ["one\n", "two\n", "rqh\n", "wvm\n", "one\n"]
    assert text(differ["report_file"]).startswith("The two texts differ, first at character 1.\n")
    assert text(same["report_file"]).startswith("The two texts are the same.\n")
    assert [len(list(made.iterdir())) for made in folder.iterdir()] == [1] * 7


def test_a_step_run_again_replaces_its_own_file(folder):
    for message in ("one", "Grüße, 你好"):
        wrote = run("write", step_id="0123456789", message=message)
        shifted = run("shift", [wrote], step_id="0123456789", shift=1)
        report = run("compare", [wrote, shifted], step_id="0123456789")
    assert text(wrote["text_file"]) == "Grüße, 你好\n"
    assert text(shifted["text_file"]) == "Hsüßf, 你好\n"
    assert "Hsüßf, 你好" in text(report["report_file"])
    assert sorted(file.name for file in folder.glob("*/*.txt")) == [
        "message.txt",
        "report.txt",
        "shifted.txt",
    ]


def test_any_id_gives_a_step_a_plain_folder_of_its_own(folder):
    (folder / "mine.txt").write_text("one", encoding="utf-8")
    ids = ("shift-letters-1", "shift-letters-2", "Step", "step", "a:b", "a/../../b", "é" * 300)
    for step_id in ids:
        run("write", step_id=step_id, message="one")
        run("shift", step_id=step_id, text_file="rel:mine.txt")
        run("compare", [run("write", message="two")], step_id=step_id, text_file="rel:mine.txt")
    made = [made.parent.name for made in folder.glob("*/*.txt")]
    assert all(
        re.fullmatch("(write-message|shift-letters|compare-texts)-[0-9a-f]{8}", m) for m in made
    )
    assert len({name.lower() for name in made}) == len(made) == 4 * len(ids)


@pytest.mark.parametrize("message", ["  a message with room around it  ", "a: b: c"])
def test_a_message_is_written_as_it_was_typed(message):
    assert text(run("write", message=message)["text_file"]) == message + "\n"


@pytest.mark.parametrize("message", ["", "   ", None])
def test_an_empty_message_is_refused(message, folder):
    with pytest.raises(NodeException, match="The message is empty"):
        run("write", message=message)
    assert not list(folder.iterdir())


@pytest.mark.parametrize("places", [*range(-30, 31), 1000])
def test_a_shift_is_taken_back_to_the_letter(places, folder):
    (folder / "mine.txt").write_bytes(AWKWARD.encode("utf-8"))
    there = run("shift", text_file="rel:mine.txt", shift=places)
    back = run("shift", text_file=there["text_file"], shift=-places)
    assert text(back["text_file"]) == AWKWARD
    assert run("compare", text_file=back["text_file"], original_file="rel:mine.txt")["same"] is True
    moved = text(there["text_file"])
    assert "é 42: 你好" in moved and (moved == AWKWARD) == (places % 26 == 0)


def test_a_chain_of_shifts_is_undone_by_their_sum():
    first = run("write", message=MESSAGE)["text_file"]
    there = first
    for places in (3, 5):
        there = run("shift", text_file=there, shift=places)["text_file"]
    for places, same in ((-8, True), (-7, False)):
        back = run("shift", text_file=there, shift=places)["text_file"]
        assert run("compare", text_file=back, original_file=first)["same"] is same


def test_the_file_a_setting_names_wins_over_the_link(folder):
    (folder / "mine.txt").write_text("abc", encoding="utf-8")
    linked = [run("write", message="xyz")]
    assert text(run("shift", linked, text_file="rel:mine.txt")["text_file"]) == "def"
    assert text(run("shift", linked)["text_file"]) == "abc\n"


def test_two_linked_steps_are_compared_whichever_was_linked_first():
    first, second = run("write", message=MESSAGE), run("write", message=MESSAGE)
    other = run("write", message="Hello from Salsa!")
    assert run("compare", [first, second])["same"] is True
    for linked in ([first, other], [other, first]):
        report = run("compare", linked)
        assert report["same"] is False
        said = text(report["report_file"])
        assert said.startswith("The two texts differ, first at character 15.\n") and MESSAGE in said


def test_the_report_shows_the_original_first_and_a_chosen_file_wins_over_a_link(folder):
    (folder / "mine.txt").write_text("one", encoding="utf-8")
    (folder / "yours.txt").write_text("two", encoding="utf-8")
    both = [run("write", message=f"link {at}", output_dir=f"rel:{at}") for at in "ab"]
    for linked, settings, shown in (
        (both, {"original_file": "rel:mine.txt", "text_file": "rel:yours.txt"}, ("one", "two")),
        (both[:1], {"original_file": "rel:mine.txt"}, ("one", "link a")),
        (both[:1], {"text_file": "rel:yours.txt"}, ("link a", "two")),
        (both, {}, ("link a", "link b")),
        # both linked and one of them chosen as well: the other is the other text
        (both, {"original_file": "rel:a/message.txt"}, ("link a", "link b")),
        (both, {"original_file": "rel:./b/message.txt"}, ("link b", "link a")),
        (both, {"text_file": "rel:a/message.txt"}, ("link b", "link a")),
    ):
        report = text(run("compare", linked, **settings)["report_file"]).split("\n\n")
        heads, held = zip(*(part.strip().split(".txt:\n") for part in report[1:]))
        assert held == shown
        assert [head.split(",")[0] for head in heads] == ["Original File", "Text File"]


def test_what_a_step_cannot_do_is_refused_in_words(folder):
    one, two, three = (run("write", message=at, output_dir=f"rel:{at}") for at in "abc")
    chosen = one["text_file"]
    none = (None, [], [None], [{}], [{"report_file": "rel:report.txt"}])  # [None]: it has not run
    for linked, has in (*((it, 0) for it in none), ([one, two], 2)):
        with pytest.raises(NodeException, match=f"shifts one text and has {has}. Set Text File"):
            run("shift", linked)
    for linked, has in (*((it, 1) for it in none), ([one], 1), ([two, three], 3)):
        with pytest.raises(NodeException, match=f"compares two texts and has {has}. Set Text"):
            run("compare", linked, original_file=chosen)
    for linked, has in ((None, 0), ([one], 1), ([one, two, three], 3)):
        with pytest.raises(NodeException, match=f"compares two texts and has {has}. Set Text"):
            run("compare", linked)
    with pytest.raises(NodeException, match="Both texts are one file, .*. Choose another"):
        run("compare", text_file=chosen, original_file="rel:./a/message.txt")
    for not_there in ("rel:no-such.txt", "rel:a"):  # a folder is no text either
        no_file = "There is no file .*(no-such.txt|a). Choose one .* and run that step first."
        with pytest.raises(NodeException, match=no_file):
            run("shift", text_file=not_there)
        for own, other in (("text_file", "original_file"), ("original_file", "text_file")):
            for linked, settings in ((None, {other: chosen}), ([one, two], {})):
                with pytest.raises(NodeException, match=no_file):
                    run("compare", linked, **{own: not_there}, **settings)
    for shift in ("three", 3.5, None, "", "--3"):
        with pytest.raises(NodeException, match="Shift is a whole number, such as 3 or -3."):
            run("shift", text_file=chosen, shift=shift)
    for which, linked in (("write", None), ("shift", [one]), ("compare", [one, two])):
        with pytest.raises(NodeException, match="Output Directory names a file"):
            run(which, linked, output_dir="rel:c/message.txt")
    assert sorted(made.name for made in folder.rglob("*")) == ["a", "b", "c"] + ["message.txt"] * 3


def test_a_step_never_writes_over_the_text_it_reads(folder):
    held = {"shifted.txt": "a text of my own\n", "report.txt": "a report of my own\n"}
    for name, own in held.items():
        (folder / name).write_bytes(own.encode("utf-8"))
    refused = {"output_dir": "rel:./"}
    with pytest.raises(NodeException, match="Output Directory of its own"):
        run("shift", text_file="rel:shifted.txt", **refused)
    for own, other in (("text_file", "original_file"), ("original_file", "text_file")):
        with pytest.raises(NodeException, match="Output Directory of its own"):
            run("compare", **{own: "rel:report.txt", other: "rel:shifted.txt"}, **refused)
    assert {name: text(name) for name in held} == held


def test_a_file_is_known_by_what_it_is_and_not_by_its_name(folder):
    """One file under several names, as on a disk where shifted.txt and SHIFTED.txt are the same."""
    (folder / "mine.txt").write_bytes(b"a text of my own\n")
    (folder / "other.txt").write_bytes(b"another\n")
    for name in ("shifted.txt", "report.txt"):
        os.link(folder / "mine.txt", folder / name)
    with pytest.raises(NodeException, match="Output Directory of its own"):
        run("shift", text_file="rel:mine.txt", output_dir="rel:./")
    with pytest.raises(NodeException, match="Output Directory of its own"):
        run("compare", text_file="rel:mine.txt", original_file="rel:other.txt", output_dir="rel:./")
    with pytest.raises(NodeException, match="Both texts are one file"):
        run("compare", text_file="rel:mine.txt", original_file="rel:shifted.txt")
    assert text("mine.txt") == "a text of my own\n"


@pytest.mark.parametrize("held", ["naïve".encode("latin-1"), b"PK\x03\x04\xff\xfe"])
def test_a_file_that_is_not_plain_text_is_named_and_refused(held, folder):
    (folder / "letter.docx").write_bytes(held)
    (folder / "mine.txt").write_text("one", encoding="utf-8")
    words = "letter.docx is not plain text in UTF-8"
    with pytest.raises(NodeException, match=words):
        run("shift", text_file="rel:letter.docx")
    for own, other in (("text_file", "original_file"), ("original_file", "text_file")):
        with pytest.raises(NodeException, match=words):
            run("compare", **{own: "rel:letter.docx", other: "rel:mine.txt"})
    assert {file.name for file in folder.iterdir()} == {"letter.docx", "mine.txt"}


@pytest.mark.parametrize(
    "held, same", [("one\r\ntwo\r\n\r\n", True), ("one\ntwo", True), ("one\ntwo ", False)]
)
def test_line_ends_and_empty_last_lines_do_not_count(held, same, folder):
    (folder / "mine.txt").write_bytes(held.encode("utf-8"))
    (folder / "original.txt").write_bytes(b"one\ntwo\n")
    found = run("compare", text_file="rel:mine.txt", original_file="rel:original.txt")
    assert found["same"] is same


def test_a_text_saved_on_windows_is_the_same_text(folder):
    (folder / "windows.txt").write_bytes(b"\xef\xbb\xbfHello from Salpa!\r\n")
    wrote = run("write", message=MESSAGE)["text_file"]
    assert run("compare", text_file="rel:windows.txt", original_file=wrote)["same"] is True
    assert text(run("shift", text_file="rel:windows.txt")["text_file"]) == "Khoor iurp Vdosd!\r\n"


def test_the_first_step_shows_no_input_and_the_last_no_output():
    for step_folder, ports in (
        ("write_message", {"num_in": 0}),
        ("shift_letters", {}),
        ("compare_texts", {"num_out": 0}),
    ):
        said = tomllib.loads((PACKAGE / step_folder / "meta.toml").read_text(encoding="utf-8"))
        assert {
            name: said["node"][name] for name in said["node"] if name.startswith("num_")
        } == ports
