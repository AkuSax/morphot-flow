# Checking the overlays: instructions for the reviewer

Thank you for helping. This is a check of whether two pictures of the same tissue line up. You do not need to be a pathologist. You need to find one target in the picture and the matching nucleus, and to say whether you could find it.

## Starting the audit

Open PowerShell in the project folder (the one containing `run.ps1`) and run:

    .\phase2\s06\ui\audit.ps1

The first time, the app shows a short tutorial and a few practice examples. Practice examples are not part of the audit, and they do show feedback. After the tutorial, the audit starts. If you stop, close the window. The next time you run the same command, it resumes at the first item you have not answered.

## What you see

Each image has two square panels side by side:

- **Left: H&E stain.** The tissue. Nuclei (the cell centres) look dark purple.
- **Right: dots.** Each dot is an RNA molecule detected in the same small region. Groups of dots form clusters.

## What you are looking for (the target)

The **target** is the isolated, dominant dot cluster in the **right** panel, together with the **left** nucleus that matches it.

- Find the cluster that stands out most clearly from the others.
- Find the nucleus on the left that matches it. Use the pattern of the neighbouring nuclei and clusters to decide which one it is.
- Do not click the most obvious nucleus, and do not click whatever happens to be near the centre of the panel.

## What to click

1. Click the centre of the matching nucleus in the **left** panel.
2. Click the target cluster in the **right** panel.
3. Press **U** (or click USABLE). The answer saves immediately and the next item opens.

A crosshair follows the mouse and shows the position in micrometres (µm). Zoom with the mouse wheel or the + and - buttons. Both panels zoom and move together. To move the picture, hold the right mouse button and drag.

## Choosing an answer

- **USABLE (U):** you identified the target cluster and its matching nucleus, and you clicked both panels.
- **UNCERTAIN (?):** you cannot identify the matching nucleus from its neighbours. Click whatever you can (zero, one or two clicks). Uncertain is a normal answer. Please use it rather than guessing.
- **UNUSABLE (N):** the two panels clearly show different tissue, or there is no target to match. Do not click.

**Flag (F):** tick it when the item is hard, and choose a reason from the list: ambiguous nucleus, several candidates, poor image, no nucleus, or other. A flag does not change what you can submit. You must choose a reason before saving a flagged answer.

## Things to know

- **No right answers are shown during the audit.** You will not be told whether you were correct, and you should not try to work out a pass or fail.
- **Do not look at any other output** (for example, a computer's prediction or another reviewer's answer) before you make your own judgment on an item.
- **Take breaks whenever you need.** Each answer is saved as soon as you submit it. The time estimate ignores long pauses: a gap of more than a minute between clicks or keys counts as one minute.
- **Changing an answer:** use Back or Next to reach the item, change the clicks or the judgment, and submit again. The new answer replaces the old one.
- **Undo:** Ctrl+Z removes your last click. If you have no clicks to undo, it takes back the answer of the item on screen (never another item).
- **Keys:** U usable, N unusable, ? uncertain, F flag, Left and Right arrows to move between items, + and - to zoom, 0 to reset the view.

## How long it takes

- Reduced audit: 68 items, about one hour to an hour and a half. The line at the top shows how many items are done and an estimate of the time left.
- Full audit: 364 items, several hours. Please plan this over more than one sitting. If you are doing both, finish the reduced audit first; the app enforces this order.
- Only one window per audit can be open at a time.

The coordinator decides how many items each audit needs. If you are told a different number, follow that number.

## Notes

When every item has an answer, the app says "Audit complete; results are scored by the coordinator." At that point you may add optional notes about particular items (for example, "the nucleus was out of focus"). Notes are for explanation only: they never change an answer. Adding notes is optional.

If something on the screen does not work, or a panel looks wrong, write down the item number and tell the coordinator. Do not try to edit any files.
