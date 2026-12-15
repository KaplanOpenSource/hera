# Issue #1170 - Applet documents

Issue: https://github.com/KaplanOpenSource/hera/issues/1170

This is the step after `ISSUE_1170_PLAN.md`. Read that plan first.

## Goal

An applet can be a document of its own.
It is only the face of a workflow. It links to the workflow and never copies it.
One workflow can have many applets.
A workflow can find its applets.

## The applet document

- Collection: Simulations, next to the workflows.
- `type`: `hermesApplet`.
- `dataFormat`: `string`. `resource`: empty text.
- `desc.datasourceName`: the applet name.
- `desc.workflowDocId`: the id of the workflow document.

Later the layout (grid, texts, images) goes into `desc` too. Not in this step.

It is made with the existing `/document/create` call. No server change.

## Decisions

- The applet always shows the saved workflow it links to. Edits to the workflow show at once.
- To have a separate copy, the user duplicates the workflow first.
- The default applet stays. The address `/<projectName>/applet/<workflowDocId>` works as today.
- The same address with an applet document id shows the linked workflow, with the applet name as the title.
- An applet whose workflow is gone shows "Workflow not found".
- A workflow finds its applets in the project documents the page already holds. No server call.
- Two applets of one workflow cannot have the same name.

## Not in this step

- The layout editor (grid, rich text, images).
- A click on an applet document in the tree opening the applet page. It opens as a plain document.
- A button that lists all applets of the project.
- Deleting a workflow does not delete its applets.
- Rename of an applet. The user can edit the name in the document details.

## Known limits

- Runs are kept by workflow name. All applets of one workflow share the run and the log.

## Design

All new code goes in `ui/client/src/components/applet/`.

### Part A - applet documents and the page

- New `appletDocs.ts`, plain functions:
  - `APPLET_DOC_TYPE = 'hermesApplet'`.
  - `isAppletDoc(doc)`: true when the type is `hermesApplet`.
  - `appletsOfWorkflow(project, workflowDocId)`: the applet documents that link to the workflow, sorted by name.
  - `newAppletDocument(projectName, appletName, workflowDocId)`: the `NewDocument` to send to create.
  - `workflowDocOfAddress(project, docId)`: the document of the address, or the linked workflow when the address is an applet. Also gives the applet document when there is one.
- `AppletPage.tsx`: use `workflowDocOfAddress`. Everything after it works on the workflow document as today.
- `AppletContent.tsx`: new prop `title`. It is the applet name for an applet document, and the workflow name for the default applet. `workflowName` still feeds Run, the graph and the log.
- `appletWorkflowStatus.ts`: no new status. A missing linked workflow gives `NoDocument`.

### Part B - the dialog

- `OpenAppletButton.tsx`: a click opens the dialog. The right-click menu is removed. Tooltip: "Applets of this workflow". Same props as today.
- `OpenAppletButtonIcon.tsx`: removed. The button shows the plain `OpenInNew` icon.
- New `AppletsDialog.tsx`, props `{ open, onClose, projectName, workflowDocId, workflowName, isChanged, save }`:
  - Title: "Applets of `<workflowName>`".
  - First row: "Default". It opens the workflow's own applet address.
  - Then one row per applet, from `appletsOfWorkflow`.
  - Below: a name field and a "Create" button. Create is off when the name is empty or already used by an applet of this workflow.
  - Create sends `newAppletDocument` with `documentApi.create` and sets the project from the answer, as `AddDocumentButton` does. The new applet then shows in the list.
  - A checkbox "Save the workflow before opening", tied to the `alwaysSaveBeforeRun` setting. Shown only when `save` is given.
  - A "Close" button.
- New `AppletsDialogRow.tsx`: the name, an "Open" button, and a delete icon. The "Default" row has no delete icon.
  - Open: opens `appletPath(projectName, docId)` in a new tab. When the checkbox is on and there are unsaved edits, it saves first with the empty-tab way that `OpenAppletButton` uses today.
  - Delete: asks with `useConfirm`, then calls `deleteDocuments`.

The two places that render `OpenAppletButton` need no change.

## Tests

In `ui/client/tests/`. Keep each file under about 300 lines.

- New `appletDocs.test.ts`: `isAppletDoc`, `appletsOfWorkflow` (none, two, another workflow's applet left out, sorted), `newAppletDocument`, `workflowDocOfAddress` (workflow id, applet id, applet with missing workflow, unknown id).
- `appletPage.test.tsx`: an applet id shows the linked workflow with the applet name as title; an applet with a missing workflow shows "Workflow not found".
- New `appletsDialog.test.tsx`: the Default row, the applet rows, "Create" makes the right document, Create is off for an empty or used name, Open opens the right address, save first when the checkbox is on, delete asks and deletes, no delete on Default.
- `openAppletButton.test.tsx`: rewritten. A click opens the dialog. The tooltip. No right-click menu.
- Fix any other applet test that the change breaks, such as `detailsViewAppletButton.test.tsx`.

## Checks

- `cd ui/client && npx tsc --noEmit`
- `npx vitest run tests/<file>` for each applet test file, one by one.
- Do not run the full suite. Do not run a vite build.

## Work split

One subagent does Part A, then Part B, then the checks. Part B needs `appletDocs.ts` from Part A.
