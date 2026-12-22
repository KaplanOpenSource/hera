# Issue #1176 - help screen when no tab is open

Issue: https://github.com/KaplanOpenSource/hera/issues/1176

Status: code is done. Still to do: the full test suite, the build, and a check by hand in a browser.

## Goal

The right panel is empty when no tab is open. Show a short help text and simple actions there.

With no project in the URL, Hera opens `defaultProject`. It holds Hera's shared setup, so the user should not be sent to add documents there. It gets a different help screen.

## What the user sees

In `defaultProject` (`WelcomeHelp`):

- "Welcome to Hera"
- "Choose a project or create a new one to start."
- The "Add project" button and a documentation button.
- The other projects as cards, in as many columns as fit. A click opens one.
- Each card shows the files folder (a long path is cut at its start), the document count, and a note when something is off with the folder. They come from `GET /project/folders`.
- Only the cards scroll. The title and buttons stay put, in the same place as in `ProjectHelp` (`HelpPage`).

In any other project (`ProjectHelp`):

- "Welcome to Hera"
- "Pick a document on the left to open it."
- "New notebook": the Add Document window, with Notebook already picked.
- "New chat": always opens a new chat tab.
- "Choose project": goes back to `defaultProject`, where the project cards are.
- A documentation button.
- The buttons are two by two: notebook and chat, then choose project and documentation.

With no project on screen (`Dashboard.tsx`):

- `WelcomeHelp`, when there are no projects or the URL names an unknown project.
- While a project loads, keep the current "No project loaded" text, so the help does not flash.

## Steps

All paths are under `ui/client/src/`.

1. `components/help/WelcomeHelp.tsx`, `components/help/ProjectHelp.tsx`, and `components/help/DocumentationButton.tsx`. One component per file. The documentation address is shared with `DashboardHeader.tsx`, not copied.
2. `AddDocumentButton.tsx`: two optional props, the first kind to pick and the button title. The defaults keep today's behavior.
3. `ChatLayout.ts`: `openNewChatTab()`, taken out of `openOrFocusChatTab()`, which then calls it.
4. `ProjectLayout.tsx`: pass `onTabSetPlaceHolder` to `<Layout>`. The tab library calls it for a panel with no tabs. Show `WelcomeHelp` for `DEFAULT_PROJECT`, else `ProjectHelp`. A new notebook opens through `handleSelectItem`, and the URL moves to it, so the tree marks it.
5. `Dashboard.tsx`: show `WelcomeHelp` as described above.

## Not changed

- Hera still opens `defaultProject` at startup.
- The server.

## Tests

In `ui/client/tests/help/`, one short file per topic:

- `WelcomeHelp`: lists the projects without `defaultProject`; a click goes to the project.
- `ProjectHelp`: the notebook button opens the window with Notebook picked; the chat button asks for a new chat.
- `ProjectLayout`: the right help shows for each project; it goes away when a tab opens and comes back when the last tab closes.
- `Dashboard`: unknown project in the URL shows `WelcomeHelp`; a loading project does not.
