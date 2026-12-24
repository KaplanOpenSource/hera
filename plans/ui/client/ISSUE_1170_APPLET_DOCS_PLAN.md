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

## Step 2 - connections

Three small links between a workflow and its applets.

### 1. From the applet page to the workflow document

Removed in step 3. The button is on the applet document instead.

- `AppletContent.tsx`: a small icon button next to the title.
- It is a plain link to `projectPath(projectName, workflowDocId)`, the workflow document in Hera-UI. It opens in the same tab.
- Tooltip: "Open the workflow in Hera".
- It shows on the default applet and on applet documents.

### 2. From the dialog to the applet document

- `AppletsDialogRow.tsx`: a new icon button on each applet document row, between "Open" and delete.
- It opens the applet document in Hera-UI in a new browser tab, at `projectPath(projectName, appletDocId)`.
- Not the same tab: only the tree can open a document tab today, and a page load would drop unsaved edits.
- Tooltip: "Show the applet document".
- The "Default" row does not have it. It has no applet document.

### 3. A badge on the applet button

- `OpenAppletButton.tsx`: a small MUI `Badge` on the icon with the number of applet documents of the workflow.
- No badge when the number is zero.
- The number comes from `appletsOfWorkflow`.

### Tests

- `appletPage.test.tsx` or a new small file: the link is there and points at the workflow document, for the default applet and for an applet document.
- `appletsDialog.test.tsx`: the new button opens the applet document's address; the Default row has none. Split the file if it passes about 300 lines.
- `openAppletButton.test.tsx`: no badge with no applets, the right number with two.

Checks are the same as above.

## Step 3 - go to a document in the same tab

### 1. Show a document from anywhere

Today only the tree can open a document tab. Add one general way, not tied to applets.

- New `src/stores/useShowDocumentStore.ts`: holds a request `{ docOid, seq }` and a `showDocument(docOid)` call. The counter makes a repeat request fresh, as in `useWorkflowFocusStore`.
- `src/components/layout/ProjectLayout.tsx`: an effect listens to the request and calls the existing `handleSelectItem(idDocId(docOid))`. It skips a document that is not in the project.
- New `src/shared/useShowDocument.ts`: a hook that gives `(docOid) => void`. It sets the address to `projectPath(projectName, docOid)` with the router, so the tree highlight follows, and then calls `showDocument(docOid)`.
- No page load. Open tabs and unsaved edits stay.

### 2. From the dialog to the applet document

- `AppletsDialogRow.tsx`: the document icon uses `useShowDocument` and no longer opens a new browser tab. Then the dialog closes, through a new `onShown` prop given by `AppletsDialog`.

### 3. From the applet document to the workflow document

- New `src/components/applet/AppletWorkflowButton.tsx`, props `{ workflowDocId }`: an icon button with the workflow icon. It uses `useShowDocument` to show the linked workflow document. Tooltip: "Go to the workflow". It is off, with the tooltip "The workflow was not found", when no document has that id.
- `src/components/details/DetailsViewDocumentContent.tsx`: one new line in the title row. It shows the button when the document is an applet document.
- The button on the applet page (from step 2) is removed. Applet users may not know Hera, so the page stays simple.

### 4. Icon buttons in the dialog

- `AppletsDialogRow.tsx`: "Open" becomes an icon button with the `OpenInNew` icon. Tooltip: "Open the applet in a new tab".
- `AppletsDialog.tsx`: "Create" becomes an icon button with the `Add` icon. Tooltip: "Create the applet". It is still off for an empty or used name.
- Use the existing `ButtonTooltip`.

### Tests

- New `useShowDocument.test.tsx`: the hook sets the address and makes a request; a repeat makes a new request.
- New `projectLayoutShowDocument.test.tsx`, or a case in an existing ProjectLayout test: a request opens the document's tab.
- `appletsDialog.test.tsx`: update for the icon buttons; the document icon asks to show the applet document, opens no browser tab, and closes the dialog. Split the file if it passes about 300 lines.
- New `appletWorkflowButton.test.tsx`: asks to show the workflow; off when the workflow is missing.
- `detailsViewAppletButton.test.tsx`: the button shows on an applet document and not on a workflow.

## Step 4 - the applet icon

- The applet icon is the workflow icon in its outlined form (`AccountTreeOutlined`), in a slightly greener color.
- `src/shared/tabKind.ts`: a new kind `TabKind.Applet` for a document of type `hermesApplet`.
- `src/shared/tabKindConfig.ts`: the icon and colors of the new kind. The tree, the tabs and the details title use it.
- `OpenAppletButton.tsx`: the button uses the same icon in place of `OpenInNew`.
- Test: one new case in `classifyDocument.test.ts`.
- `AppletsDialogRow.tsx`: the "Show the applet document" button uses the applet icon.
- The count badge on the applet button sits at the top right, the usual place.

## Step 5 - two small gaps

### 1. Open the applet from its document

- New `OpenAppletPageButton.tsx`, props `{ projectName, docId }`: opens the applet page in a new tab. Tooltip: "Open the applet in a new tab".
- `DetailsViewDocumentContent.tsx`: one new line. The button shows on an applet document, before "Go to the workflow".

### 2. Deleting a workflow deletes its applets

- `appletDocs.ts`: new `withLinkedApplets(project, docOids)`. It gives the ids, plus the applets that link to a workflow among them.
- `src/io/deleteDocuments.ts`: uses it, so every way to delete a document does this.
- The delete question names the applets that go with it. `appletDocs.ts` has `deletedAppletsMessage(docOids)`, and the three delete questions pass it as their message.

### Tests

- New `openAppletPageButton.test.tsx`.
- `appletDocs.test.ts`: `withLinkedApplets`.
- `documentOperations.test.ts`: a deleted workflow takes its applet.
- `detailsViewAppletButton.test.tsx`: the open button shows on an applet document.
