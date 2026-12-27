# Box grid

A general part for arranging boxes on a grid. It knows nothing about Hera, applets or workflows.
It comes before the applet layout work (`ISSUE_1170_APPLET_LAYOUT_PLAN.md`, now in a git stash).

## Goal

A grid of boxes that a user can arrange by hand, and a demo page to try it.
When the demo feels right, the applet layout will use it.

## What the user can do

- Move a box. It stays in the row where it is dropped.
- Resize a box.
- Drop a box into a row that has no room. The boxes in that row then share the width equally.

## Decisions

- The code is in `ui/client/src/elements/boxGrid/`. It imports nothing from the rest of Hera-UI.
- It gets a list of boxes (id, place, size) and a way to draw each box. It reports the new places.
- It has a switch for "can edit". When off, nothing moves.
- The package `react-grid-layout` is used only inside this folder.
- The rules for places are plain functions with their own tests.
- A box stays in the row where it is dropped. It does not jump up next to other boxes.
- A row that is fully empty is closed after a drop, a resize or a removal. Not while dragging.
- The resize mark is small and soft.
- In edit mode, a thin line with a "+" shows between two rows under the mouse. A click asks the owner to add something at that row.

## The demo

- A page of its own: `http://localhost:5173/src/elements/boxGrid/demo/index.html`, with the normal `npm run dev`.
- It does not need the Hera server. It is not part of the Hera-UI app or its build.
- It shows some sample boxes, an "edit" switch, "Add box", "Reset", and the places as JSON.

## Steps

1. Add the package again.
2. The place rules and their tests.
3. The grid part and its tests.
4. The demo page.

One subagent does the steps in order.

## After this

Bring back the stash and make the applet layout use the box grid.
