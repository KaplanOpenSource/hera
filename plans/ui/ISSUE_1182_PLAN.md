# Issue 1182 - Detect notebooks takes long

Detection walks the whole files folder. In a deep folder tree this is slow.
Today it runs on every project open, so the cost comes back each time.

## When it runs

- Project create: the server detects in `/project/create`. No change.
- Files folder changed: after the config document is saved with a new
  `filesDirectory`, the client calls `/project/detectNotebooks`.
- Button: "Detect notebooks" in the project's Actions menu.
- It no longer runs on project open or on startup.

## Changes

1. Server: the search moves to `project_api/find_new_notebooks.py`. It uses
   one `os.scandir` loop (one read per folder, no recursion) instead of `glob`, skips hidden folders (as glob did), and drops
   notebooks already tracked. `detect_notebooks` only adds what it returns.
2. `src/io/detectNotebooks.ts`: drop the view setting check. Say
   "No new notebooks found" when none were added.
3. Remove the calls from `fetchInit.ts` and `FetchProjects.tsx`.
4. Remove the `detectNotebooks` view setting and its checkbox.
5. New `src/components/project/DetectNotebooksButton.tsx`, in
   `ProjectActionsButton.tsx`. Disabled when the project has no folder.
6. `useShownDoc.saveShownDoc`: if the saved doc is the config document and
   its `filesDirectory` changed, call `detectNotebooks` (not awaited).
7. Tests: update the client tests and the server test.

## Later

- Depth limit and skip folders with many entries, as the issue suggests.
