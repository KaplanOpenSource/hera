# Issue #1195 - blank screen on Chrome at startup

Issue: https://github.com/KaplanOpenSource/hera/issues/1195
First report: https://github.com/KaplanOpenSource/hera/issues/1175

Status: steps 1 and 2 are done. Still to do: the full test suite, the vite build and the check by hand in Chrome.

## The problem

After "Starting Hera..." the screen goes blank in Chrome. The same setup works in Firefox.
The console shows React error 185: "Maximum update depth exceeded".

## What we know

- The crash is in the tab bar of `flexlayout-react` 0.9.1, in its `useTabOverflow` code.
- We found this by matching the crash position (line 189, column 12493) to the old bundle `index-DzUWSugn.js`, from commit `9c2e2640f`.
- The call that fails is `setHiddenTabs(newHiddenTabs)` in `updateHiddenTabs`.
- A layout effect makes this call. The effect runs again when the tab panel's width or height changes.
- Each call makes React draw again. So a size that keeps changing gives an endless loop.
- We still use 0.9.1, so the bug is still there.
- The `init`, `getJson` and `closeSnackbar` lines in the log are not the cause. They only started the redraw.
- The library's issue 517 is a different case. It needs sticky buttons, and we have none.

## What we guess

- `useFlexlayoutTheme` in `ui/client/src/theme.ts` adds the library's style file in an effect.
- So the layout is always drawn once before its styles are loaded. Sizes can jump then.
- This was not reproduced. There was no Chrome on the machine.

## Step 1 - wait for the styles

- `useFlexlayoutTheme` returns whether the style file has loaded.
- `ProjectLayout.tsx` draws `<Layout>` only when it has. Until then it draws an empty box of the same size.
- If the style file fails to load, log the error and draw the layout anyway.
- If the style file is already loaded when the component mounts again, draw at once.
- A switch between light and dark must not remove the layout. That would drop open tabs' state.
- The test browser (jsdom) may never fire the "load" event. Handle this in the test setup, not in the app code.

## Step 2 - update the library

- Update `flexlayout-react` from 0.9.1 to 0.11.2 with npm.
- In 0.11.2 the effect no longer depends on the width and height. It uses a `ResizeObserver`.
- First read what changed in 0.10 and 0.11, and check it against our code:
  - `src/components/layout/` (mainly `ProjectLayout.tsx` and `LayoutModel.ts`)
  - `src/components/chat/ChatLayout.ts`
  - `src/shared/tabKindConfig.ts` and `src/theme.ts`, which use the library's CSS class names
- Change only what the update needs.

## Tests

- New `ui/client/tests/flexlayoutTheme.test.tsx`:
  - no layout before the style file loads
  - the layout shows after it loads
  - the layout shows after a load error
  - a theme switch keeps the layout
- Run these after each step, one file at a time: `outputTabs`, `canvasAutoSwitch`, `chatTab`, `projectLayoutShowDocument`, `canvasTabs`, `tabSync`, `layoutReset`.

## Checks

- `cd ui/client && npx tsc --noEmit`
- Do not run the full test suite or a vite build on this machine. The user runs those steps of `ui/client/TEST_UI.md`.
- By hand in Chrome: load the page with the cache off and a slow network, resize the window, open many tabs, switch the theme.
- Ask the person who had the crash to try the new version in Chrome. Do not close the issue before that.

## Work split

One subagent does step 1 and its tests. Then one subagent does step 2. The main chat checks each one.
