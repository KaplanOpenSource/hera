# Issue #1175 - show an error page instead of a blank screen

Issue: https://github.com/KaplanOpenSource/hera/issues/1175
Related: `ISSUE_1195_PLAN.md` (the crash that showed the problem)

Status: steps 1 and 2 are done. Step 3 waits for the user to try the error page in the browser.

## The problem

When the UI crashes while drawing, React removes the whole page. The user sees a blank screen.
The error is only in the browser console, so users cannot tell us what happened.

## What we want

An error page with:

- a short message: "Hera hit an error"
- a "Reload" button
- a "Show details" button, closed at first
- a "Copy" button that copies the details

No GitHub report button. Nothing is sent anywhere.

## Step 1 - emulate an error (temporary)

- New `ui/client/src/components/error/CrashTest.tsx`. It throws an error when the address has `?crash`.
- Read the address once, when the file loads. The app may change the address at startup.
- Mark every line that uses it with `// TEMP #1175`, so it is easy to find and remove.
- Check by hand: `http://localhost:5173/?crash` gives a blank screen, as in the issue.

## Step 2 - error page for the whole app

- New `ErrorCatcher.tsx` in `ui/client/src/components/error/`. It catches a crash in anything inside it and draws an error view instead.
  React allows this only in a class component.
- New `ErrorPage.tsx` in the same folder: the message and the buttons.
- In `App.tsx`, put `ErrorCatcher` inside `ThemeProvider` and around everything else. The page then keeps the app colors.
- "Reload" reloads the browser page.
- The details hold:
  - the error text and its stack (the list of calls that led to it)
  - the React component list
  - the Hera version and build number, or "unknown" if the crash came before the server answered
  - the browser name, the page address and the time
- The error must still show in the console.
- "Copy" uses `navigator.clipboard`. Browsers turn it off when the page is opened over plain http from another machine.
  In that case open the details and select the text, so the user can press Ctrl+C.

## Step 3 - remove the emulated error

- Only after the user has tried step 2 in the browser and says it is good.
- Delete `CrashTest.tsx` and every `TEMP #1175` line.
- `grep -rn "TEMP #1175\|CrashTest" ui/client/src ui/client/tests` must find nothing.

## Tests

New `ui/client/tests/errorPage.test.tsx`. It uses its own throwing component, not `CrashTest`, so it stays after step 3.

- a crash shows the message, not a blank page
- the details are closed at first and open on click
- "Copy" copies the error, the component list and the version
- "Copy" without `navigator.clipboard` opens and selects the details
- "Reload" reloads the page

## Checks

- `cd ui/client && npx tsc --noEmit`
- Run one test file at a time: `errorPage`, `Dashboard`.
- Do not run the full test suite or a vite build on this machine. The user runs those steps of `ui/client/TEST_UI.md`.
- By hand: open the `?crash` address in light and dark mode, and try every button.

## Not included

- Errors in button clicks and server calls. They do not blank the screen.
- A crash in the theme code itself, since the error page is inside it.
- Readable names in the built version. There the details show short names, like "React error #185" in #1195.

## Work split

One subagent does step 1. Then one subagent does step 2 and the tests. The main chat checks each one.
Step 3 is a tiny edit, done in the main chat after the user's OK.
