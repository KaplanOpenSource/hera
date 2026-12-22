# Issue #1141 - small changes to the workspace explorer

Issue: https://github.com/KaplanOpenSource/hera/issues/1141

Status: steps 1-4 are coded (step 4 replaces the step 3 fold button and strip). The touched and related tests and tsc pass. Left: full test suite, build, browser check of step 4.

## Goal

- A button hides and shows the workspace explorer panel.
- Repositories sit at the bottom of the panel. Already done, no work.
- No "Project <name>" row in the tree. The "Workspace Explorer" title takes its place.
- The three-dots actions button sits in the title.
- Hover on the title shows the project path. A click copies it. The user can see both.

## Decisions

- The issue does not say where the button goes, or if it hides the panel or folds the section. We hide the whole panel, with a button at the far left of the header, so it is always in reach.
- The old row was the only way to open the project config, and the folder row the only way to browse the project files. Both move into the three-dots menu, so nothing is lost.

## Step 1: hide and show the panel

- `Dashboard.tsx`: hold `treeCollapsed` state and pass it to `ProjectLayout` and `DashboardHeader`. "Reset panel layout" also shows the panel again.
- `DashboardHeader.tsx`: toggle button, label "Collapse workspace explorer" / "Expand workspace explorer".
- `LayoutModel.setTreeVisible`: today it deletes the tab and adds it back in the wrong shape (tab strip shown, wrong width). Fix this:
  - The panel comes back on the left, with its old width and no tab strip.
  - The tree stays mounted, so search text, open branches and selection stay, and no document tab opens or takes focus.
  - First choice: set the tree tabset weight to 0 with `Actions.adjustWeights`, and restore the old weight after.
  - If the user drags the hidden panel open, the next button click must still make sense.

## Step 2: the title

- `DocumentTreeWhole.tsx`: remove the root `TreeItem` and the folder row. The groups and documents become the top level.
- Remove every use of the `project-documents` id.
- `ProjectTreeView.tsx`: the title shows a tooltip with the path and "Click to copy", then "Copied!" for 2 seconds. A small copy icon shows it can be copied.
- With no path: the tooltip says "No directory", there is no copy icon, and a click does nothing.
- A click on the title does not clear the tree selection.
- `ProjectActionsButton` goes in the title box, at the right end. Its menu gets "Project config" and "Browse project files" (disabled with no path).
- The copy title is its own component, in its own file.

## Tests

- Update `tests/ProjectTreeView.test.tsx`.
- New short test files for the title and for hide / show.
- Run the touched test files and `npx tsc --noEmit`.

## Step 3: changes after the user's review

This step replaces the header button from step 1 and the click on the title from step 2.

- The button folds the whole side panel, to give more room for the documents. The user did not see it in the header, so it moves:
  - Panel open: a fold button in the side panel, in the top row, to the right of the search box.
  - Panel folded: a narrow strip on the left edge of the page, below the header, with an unfold button at its top.
  - Remove the button from `DashboardHeader.tsx`, with its props.
  - Keep the folded state in a small store, `src/stores/useExplorerPanelStore.ts`, so no handler passes through the tab code. "Reset panel layout" still unfolds.
  - The strip is its own component. `ProjectLayout` keeps its `treeCollapsed` prop.
  - If the user drags the folded panel open with the splitter, the strip must go away (the state becomes open).
- A click on the "Workspace Explorer" text opens the project config, the same as the menu button.
- The copy icon next to the text is now its own button, and it copies the path.
- The tooltip on the copy icon says it is the project's folder: "Project folder: <path>", then "Click to copy" / "Copied!".
- The tooltip on the text says "Open project config" and also shows the project folder path.
- With no path: no copy icon, and the text tooltip says "No project folder".
- Neither click clears the tree selection.

## Step 4: put the button on the separator

The issue's image shows a thin arrow in the middle of the separator between the side panel and the documents. This replaces the fold button and the strip from step 3.

- One button on the separator, half way down: a tall thin "<" when open, ">" when folded. Same labels as before.
- Remove `FoldExplorerButton`, `ExplorerUnfoldStrip`, and the extra row around the search box.
- New component `src/components/layout/ExplorerSeparatorButton.tsx`, drawn inside the separator with a React portal, so it moves with it.
  - Only the separator beside the explorer gets it.
  - It must survive a layout reset, a changed project, and a maximized panel.
- Pressing the button does not start a drag. Dragging the rest of the separator works as before. Touch works too.
- Folded: the separator and its button stay on the left edge, and the button is easy to click.
- The state store stays. Dragging open and "Reset panel layout" still unfold.
- The button is as wide as the separator, with no border or background: only the arrow shows, like in the image.
