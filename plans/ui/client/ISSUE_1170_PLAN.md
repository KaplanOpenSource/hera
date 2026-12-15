# Issue #1170 - Workflow applets (minimal version)

Issue: https://github.com/KaplanOpenSource/hera/issues/1170

## Goal

Let a person run a saved workflow from a simple page.
The page shows the workflow's parameters, a Run button, the graph and the log.
The graph is read-only. The user sees the flow and which step runs.
The person does not need to know Hera or Hermes.

## What an applet is

Every saved workflow is an applet. There is no export and no copy.
An applet is another view of the same workflow document.

Address: `/<projectName>/applet/<docId>`

The page shows no Hera-UI controls: no header, no tree, no tabs.
It shows the graph read-only, so the user sees the flow and which step runs.
An "Open as applet" button on a workflow opens this address in a new browser tab.
To share an applet, copy the address.

## Decisions

- React, inside the Hera-UI client. No server change.
- The applet shows the saved workflow.
- The "Open as applet" button can save first. It has the same right-click menu and the same "always save before run" setting as the Run button.
- The form shows only `general.Parameters` nodes. One section per node. No merging.
- A workflow with no such node shows only the Run button.
- Typed values stay in the browser. They are never saved to the document.
- Run sends the whole edited document, as the normal Run does.
- After a run the user sees the log only.
- Read-only means the graph cannot be edited. The server does not block anything.
- Values that are references (text with `{`) are shown locked.

## Not in this version

- The issue's export button, `.applets` folder, applet name and applets list.
- Aliases (a name in the address instead of the doc id).
- Preset defaults for some parameters.
- Descriptions for the applet and its parameters.
- A result view beyond the log (map, table, file download).
- Saving a user's values.
- A real block on the server.

## Known limits

- The server runs one workflow at a time. A second user gets a "busy" message.
- Each run deletes `<workflowName>_targetFiles`. Old result files are lost.
- File and data source values cannot be told apart from plain text. They stay editable.
- Applet runs are saved in the same run history. They show in the normal UI's past runs.
- A page reload during a run loses the run on the page. The server keeps running it.
- `localhost` works only on the same machine.

## Design

All new code goes in `ui/client/src/components/applet/`. The feature stays self-contained.

### Part A - address and page

- `src/shared/projectPath.ts`: add `appletPath(projectName, docId)`.
- `src/App.tsx`: add `<Route path="/:projectName/applet/:docId" element={<AppletPage />} />`.
- `src/components/ServerReadyGate.tsx` line 54: do not redirect when the address is an applet address.
- New `AppletPage.tsx`:
  - Mounts `FetchProjects` with the project name from the address.
  - Reads the project from `useProjectStore` and finds the document by `docid`.
  - Shows a message when: still loading, project not found, document not found, not a workflow.
  - Holds the edited `desc` in `useState`. It must not reset when the project reloads.
  - Shows the workflow name, the form, the Run button, the read-only graph and the log.
  - The graph and the log sit side by side, in boxes of fixed height. The log scrolls inside its box.
- New `AppletStatusMessage.tsx`: shows the message for a page status.
- New `appletWorkflowStatus.ts`: tells what the page can show.
- New `AppletContent.tsx`: shows the title, the form, the Run button, the graph and the log.
- Does not mount `Dashboard`, `DashboardHeader` or `ProjectLayout`.
- `WorkflowRunPoller` is already mounted in `App.tsx` above the routes. Do not mount it again.

### Part B - parameters form

- New `appletParams.ts`, plain functions:
  - `parametersNodeNames(block)`: names of `general.Parameters` nodes, in `nodeList` order.
  - `isLockedValue(value)`: true for a string that contains `{`.
  - `descWithParamValue(desc, nodeName, path, value)`: sets one value, keeps the nesting, then calls `syncParameters`.
- New `AppletParamsForm.tsx`, props `{ desc, setDesc }`:
  - One titled section per node. Nothing when there are none.
  - Walks nested objects and lists. Shows only the leaf values.
  - A leaf uses the existing `DetailsViewItemSingle`.
  - Each row is its own small file, `AppletParamRow.tsx`.
  - A locked leaf is a disabled text field. An empty (null) value is locked too.
  - No add, rename or delete of keys.
- Reuse `getWorkflowBlock`, `isTopLevelBlock` and `nodeWithParamValue` as they are.
- No validation call. `general.Parameters` has no checks on the server.

### Part C - run, log and button

- New `AppletCanvas.tsx`: shows the graph read-only. It outlines the step that runs. Edits go nowhere.
- New `AppletRunLog.tsx`: shows `WorkflowOutputView` fed from `useWorkflowRunStore` for this workflow. No past-runs list.
- New `useAppletLogFilters.ts`: in the applet tab, the log hides Info, Debug and Technical lines at first, and saves its filter choices apart.
- `AppletPage` renders the existing `RunWorkflowButton` with the edited doc, without `save` and `isChanged`.
- "Busy" uses the snackbar the button already shows. No change to the button.
- New `OpenAppletButton.tsx`, props `{ projectName, docId, isChanged, save, sx }`:
  - Left click opens `appletPath(...)` in a new tab. It saves first when the `alwaysSaveBeforeRun` setting is on and there are unsaved edits.
  - Right click opens a menu: "Open applet", "Save and open applet", and the same on/off items for the setting as the Run button.
  - When it saves first, it opens an empty tab in the click, saves, then sends that tab to the applet address. Browsers can block a tab opened after the save.
  - Tooltip: "Open as applet in a new tab (shows the saved workflow, right click for options)".
- New `OpenAppletButtonIcon.tsx`: the icon, with a small save badge while the setting is on.
- `src/components/workflow/WorkflowCanvasPanel.tsx`: add `OpenAppletButton` to `actionButtons`, next to Run. Pass `isChanged` and `save`.
- `src/components/details/DetailsViewDocumentContent.tsx`: the button also sits in the document details title row, next to Run.

## Tests

New files in `ui/client/tests/`:

- `appletPath.test.ts`
- `appletParams.test.ts`: no node, two nodes, nested value, locked value, both nestings.
- `AppletParamsForm.test.tsx`: sections, edit a value, bool, locked field.
- `appletPage.test.tsx`: the four message states, and the form keeps values on project reload.
- `appletRoute.test.tsx`: the address shows the applet, no header or tree, address unchanged.
- `appletRun.test.tsx`: Run sends the edited doc and does not save, busy message, log after a run.
- `appletRunLog.test.tsx`: no run, running, done, failed, no past-runs list.
- `openAppletButton.test.tsx`: opens the right address, has the tooltip, saves first when asked, the menu, the badge.
- One new case in `serverReadyGate.test.tsx` for the no-redirect rule.

`tests/execPython-coverage.md` needs no new row. No new server call is added.

Before reporting done, follow `ui/client/TEST_UI.md` in order.
Run only the relevant test files, not the full suite.

## Templates for trying applets

Two new files in `ui/client/src/components/workflow/templates/`.
A file there shows up in the canvas templates menu by itself. No code change.
Both use only `echo` and `sleep`. Steps read values as `{<node>.output.<name>}`.
Each step's command is one text, because Hermes does not fill references inside a list.

- `Applet One Step.json`: one `general.Parameters` node and one step.
- `Applet Three Steps.json`: two `general.Parameters` nodes and three steps in a row.

The values cover text, a whole number, a decimal number and a yes/no value.

## Work split (subagents)

1. Part A: address, gate rule, `AppletPage` shell with messages, and its tests.
2. Part B: `appletParams.ts`, `AppletParamsForm.tsx`, and their tests.
3. Part C: `AppletRunLog.tsx`, `OpenAppletButton.tsx`, the toolbar line, and their tests.
4. Last, one agent joins B and C into `AppletPage` and runs the checklist.

Parts A, B and C touch different files and can run in parallel.

## To confirm during the work

- How `/init` answers for an unknown project on an applet address.
- That the server sends a three-part address to the React app.
- That Hermes does not need `desc.parameters` beyond what `syncParameters` writes.
