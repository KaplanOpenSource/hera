# Chat panel split - plan

Issue: #543. `ui/client/src/components/chat/ChatPanel.tsx` is 220 lines and does four jobs.
Split out the visual parts into small files. No change in behavior.

## Now: the visual parts (in `ui/client/src/components/chat/`)

1. `ChatPromptBox.tsx`: the bottom part. "Send project details" switch, "New chat", the text box, Ask or Stop.
   It keeps the typed question and the switch itself, and hands them to the panel on ask.
2. `ChatLastPair.tsx`: the last question with its alerts, pieces table, answer, token line and progress bar.
   It gets plain props, not one big object.
3. `ChatPairView.tsx`: one earlier pair: question, answer, token line.
4. `ChatTurnTokenLine.tsx`: the token line wrapper (today `TurnTokenLine` inside `ChatPanel.tsx`).
5. `chatTexts.ts`: the text constants (`SEARCH_FAILED_TEXT`, `NEW_CHAT_TEXT`, ...).

The ask and stop logic and the answer state stay in `ChatPanel.tsx`.

## Not now

- Moving the ask and stop logic into a hook (`useChatAnswer.ts`). Not sure it helps; decide later.

## Tests

- Update imports of the text constants to `chatTexts.ts`. No other test changes should be needed.
- If a test must change for another reason, say why.
