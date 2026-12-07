# Collapsible Repositories and Chats sections

## Goal

In the project tree panel, the "Repositories" and "Chats" sections can fold.
Both start folded.

## Design

- New component `ui/client/src/components/project/CollapsibleSection.tsx`.
  - Props: `title: string`, `actions?: ReactNode`, `children: ReactNode`.
  - Header row: a small chevron icon button (ExpandMore / ChevronRight), the title (same overline style as today), then `actions`.
  - Clicking the chevron or the title toggles. Clicking an action button does not toggle.
  - Own `useState(false)`: folded by default. Body in MUI `Collapse` with `unmountOnExit`.
  - Chevron button has `aria-label` "Expand <title>" / "Collapse <title>" and `aria-expanded`.
- `RepoTreeWhole.tsx`: wrap the header + tree in `CollapsibleSection` with title "Repositories"; the add / edit-temp buttons go in `actions`. Context menu and confirm dialog stay outside the fold.
- `SavedChatsList.tsx`: wrap in `CollapsibleSection` with title `CHATS_TITLE`; the new-chat button goes in `actions`.
- No change to `ProjectTreeView.tsx`.

## Tests

- New `ui/client/tests/collapsibleSection.test.tsx`: starts folded, chevron opens and closes, action click does not toggle.
- Existing tests that look inside Repositories or Chats must first click the expand button. Fix them: `savedChatsOpen`, `chatDelete`, `chatSave`, `chatTabsLayout`, `repoTreeInteractions`, `ProjectTreeView`, `treeInteractions`, `TwoUiSync`, `Dashboard` (only those that break).
- Run only the touched test files, then follow `ui/client/TEST_UI.md`.

## Step 2: bottom alignment and title boxes

- Repositories and Chats sit at the bottom of the panel. Documents stay at the top.
  - In `ProjectTreeView.tsx`, the root `Box` (minHeight 100%) becomes a flex column.
  - Wrap `RepoTreeWhole` and `SavedChatsList` in one `Box` with `mt: 'auto'`, so empty space goes above them.
  - When the documents tree is tall, the panel scrolls as today (the parent `Paper` in `TreeTab.tsx` already has `overflow: auto`).
- Each section title is in an emphasised box: Workspace Explorer, Repositories, Chats.
  - New component `src/components/project/SectionTitleBox.tsx`: a full-width row with a light tinted background (theme primary at low alpha), a left accent border in primary color, small rounded corners, small padding. It holds the overline title text and any extra row content passed as children.
  - `CollapsibleSection` uses it for its header row (chevron, title, actions inside the box).
  - `ProjectTreeView` uses it for the "Workspace Explorer" title.
- Keep the title boxes compact: small padding, small margins between sections, small chevron and action buttons.

## Step 3: fix unhandled errors in startupKeepsUrlProject test

- CI fails with "items is not iterable" from `useChatStore.setChatList`, run from `tests/startupKeepsUrlProject.test.tsx`.
- Cause: the test's fake server has no answer for `GET /llm/chats/<project>`, so it falls to the catch-all `{ project }` with no `chats` list.
- Fix: in `answerAsServer`, answer `/llm/chats/` with `{ canSave: true, chats: [] }`, before the catch-all.
- Check: the test file runs with no unhandled errors (vitest exit code 0).

## Step 4: fix the centralRepo integration test

- CI: `tests/integration/centralRepo.integ.test.tsx` "central repo folder renders filtered files via the UI" cannot find the central repo folder.
- Cause: Repositories now starts folded, so the folder row is not in the page.
- Fix: after `renderApp`, wait for the "Expand Repositories" button (`findByRole`, it appears once the app loads), click it, then look for the folder. Update the old comment that says nothing needs expanding.
- No other integration test looks inside Repositories or Chats.
