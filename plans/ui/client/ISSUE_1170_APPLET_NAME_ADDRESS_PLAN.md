# Issue 1170 - open an applet by its name

## Goal

- The applet page opens at `/<projectName>/applet/<appletName>`.
- The old address with a document id still works.

## Behavior

- The last part of the address is a document id or an applet name.
- The page looks for a document with that id first. So old links never change.
- When no document has that id, it looks for an applet document with that name.
- The default applet has no name of its own. It stays on the workflow document id.
- A name that is not found shows "Workflow not found", as a missing id does today.
- The "Open" buttons of an applet document use the name. The "Default" row keeps the id.
- An applet name must be unique in the whole project. Today it is unique only inside one workflow.
- Rename is not checked. When two applets have the same name, the address shows the first one by document order. The id address still reaches each one.
- A rename breaks an old name link. The id link keeps working.

## Code

- `src/App.tsx`: the route becomes `/:projectName/applet/:appletKey`. Only the param name changes.
- `src/components/applet/appletDocs.ts`:
  - `workflowDocOfAddress(project, appletKey)`: finds by id, then by applet name.
  - New `appletNameUsed(project, name)`: true when an applet document of the project has this name.
  - New `appletAddressKey(doc)`: the name for an applet document, the id for any other document.
- `src/components/applet/AppletPage.tsx`: reads `appletKey` from the address. The typed values are kept per found document id, not per address text.
- `src/shared/projectPath.ts`: `appletPath(projectName, appletKey)` encodes the key with `encodeURIComponent`.
- `src/components/applet/AppletsDialog.tsx`: "Create" is off when the name is used by any applet of the project. Each applet row gets the name as its address key.
- `src/components/applet/AppletsDialogRow.tsx`: new prop `appletKey` for the address. `docId` still serves show and delete.
- `src/components/applet/OpenAppletPageButton.tsx`: the prop becomes `appletKey`. `DetailsViewDocumentContent.tsx` passes the applet name.

## Tests

- `appletDocs.test.ts`: find by name, id wins over name, unknown name, `appletNameUsed`, `appletAddressKey`.
- `appletPath.test.ts`: a name with spaces and signs is encoded.
- `appletPage.test.tsx`: a name address shows the applet.
- `appletRoute.test.tsx`: the name address reaches the applet page.
- `appletsDialog.test.tsx`: Create is off for a name used by an applet of another workflow; Open uses the name.
- `openAppletPageButton.test.tsx` and `detailsViewAppletButton.test.tsx`: the address uses the name.
- Update `tests/execPython-coverage.md` only if a call site changes.
