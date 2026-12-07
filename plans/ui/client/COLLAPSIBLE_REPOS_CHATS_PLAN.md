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
