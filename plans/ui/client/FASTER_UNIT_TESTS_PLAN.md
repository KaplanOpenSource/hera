# Faster client unit tests

Goal: make the unit tests in `ui/client/tests` faster. Test setup only, no change in `src/`.
Integration tests must keep working as they do today.

## Step 1 - Bundle the MUI libraries in advance

Loading `@mui/icons-material` costs about 1 second in each of 55 test files.

- In `ui/client/vite.config.ts`, under `test`, turn on `deps.optimizer.client`.
- Include `@mui/icons-material` and `@mui/material`.
- Trial: `addDocument` loading went from 1.47 to 0.38 seconds.

## Step 2 - Leave MUI's CSS out of the tests

jsdom is slow at reading CSS. MUI adds hundreds of `<style data-emotion>` blocks.

- Add a helper in `tests/helpers/`, called from `tests/setup.ts`, that empties these blocks.
- Add a second function there to keep the CSS, for a test file that checks styles.
- Use it only in files that fail without the CSS. Known: `chatTokens`. Likely: `WorkflowFlowNode`,
  `boxGridInsertZones`, `appletLayoutEditorLabel`.
- Do not fake `getComputedStyle`. That would break the checks for hidden elements.
- Trial: `addDocument` tests went from 3.55 to 1.53 seconds.

## Step 3 - No jsdom for logic-only tests

- Add `// @vitest-environment node` as the first line of `.test.ts` files that need no page.
- Keep it only where the file still passes.
- Saves about 0.3 seconds per file.

## Step 4 - Update the notes

- `tests/SLOW_TESTS.md` says only the first query in a file is slow. That is no longer true. Fix it briefly.

## Checks

- Do not weaken or delete any test assertion.
- Compare pass/fail and times before and after.
- Run the unit tests in small batches, never all at once. Leave out `tests/integration`.
- Run `npx tsc --noEmit`.
