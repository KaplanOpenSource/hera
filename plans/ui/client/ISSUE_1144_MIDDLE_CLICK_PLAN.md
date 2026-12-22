# Issue #1144 - close tabs with a middle click

Issue: https://github.com/KaplanOpenSource/hera/issues/1144

Status: code is done. Still to do: the full test suite and a check by hand in a browser.

## Goal

A middle click on a tab closes it, the same as its X button.

## Steps

- `ProjectLayout.tsx`: pass `onAuxMouseClick` to `<Layout>`. The tab library calls it on a middle click.
- React only to the middle button, on a tab that can be closed.
- Send the close through `handleAction`, so the same cleanup runs as for the X button.
- Ignore a middle click in the tab's rename box. On Linux it pastes text there.
- Test in `ui/client/tests/tabMiddleClick.test.tsx`.
