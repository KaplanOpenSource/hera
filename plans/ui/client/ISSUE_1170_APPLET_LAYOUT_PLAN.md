# Issue #1170 - Applet layout

Issue: https://github.com/KaplanOpenSource/hera/issues/1170

This is the step after `ISSUE_1170_APPLET_DOCS_PLAN.md`.

## Goal

The author of an applet can arrange its title and parameters.
The applet page shows the result. The applet user cannot change it.

## What the author can do

- Move and resize the title and each parameter.
- Hide a parameter or the title, and bring it back.
- Add plain text, in three sizes: small, normal, heading.
- Change the label of a parameter. An empty label goes back to the parameter's own name.
- Go back to today's look with one "Reset layout" button.

## Decisions

- The layout is edited in the applet document in Hera-UI. Whoever can edit the document can edit the layout.
- The editor looks exactly like the applet page. No frames, no input fields around the text.
- A frame, the X and the text size choice show only on the box the mouse is on.
- A click on a text lets the author type in place, in the text's real size.
- The applet page only shows the layout.
- The layout is JSON inside the applet document. No file. No server change.
- The document's normal "Update Document" button saves it.
- The default applet has no layout. An applet with no layout looks as today.
- Run, the graph and the log stay where they are.
- A hidden parameter still runs with its saved value.
- Boxes start at full width.
- New boxes are added with the "+" between rows. It opens a menu: "Text" and the hidden boxes. The new box lands at that row.
- The toolbar has no "Add" menu. It has only "Reset layout".
- The mouse shows a text caret over words that can be edited.
- A new workflow parameter shows at the bottom. A removed one is dropped.
- Boxes snap to a grid. The grid is the general box grid, see "The grid" below.

## Not in this step

- Rich text.
- Images.
- A layout for the default applet.

## Steps

1. **The layout data.** The JSON shape, and today's look as the starting layout.
2. **The applet page.** It shows the layout when the applet has one.
3. **The editor.** A grid in the applet document, with "Add" and "Reset layout".
4. **Tests** for each step, then the type check.

New code goes in `ui/client/src/components/applet/layout/`.
One subagent does the steps in order.

## The grid

The applet layout does not use `react-grid-layout` directly.
It uses the general box grid in `ui/client/src/elements/boxGrid/` (see `BOX_GRID_PLAN.md`).
So boxes in a row share the width when one is dropped in.
