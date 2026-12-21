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

## Next: one answer state instead of flags

1. New `ui/client/src/components/chat/ChatAnswerStateEnum.ts`:
   `Idle, Running, Done, Failed, Cut, Stopped, Error` (string values, like `FolderStateEnum`).
2. In `ChatPanel.tsx`, replace `busy`, `failed`, `cut`, `stopped` and the "has error" part with one state value.
   The error text stays as its own field, used only with `Error`.
3. Stop sets `Stopped` at once, so the progress bar hides right away (small, wanted change).
4. When the stream ends, do not overwrite `Stopped`, and ignore the end of an older answer
   (a new question may start before the stopped stream has closed).
5. `ChatLastPair` and `ChatPromptBox` take the one state value instead of the flags.

## Next: ChatObj (high level)

Goal: the chat's data logic lives in one class, `ChatObj`. `ChatPanel` only streams and draws.

1. `ChatObj` (in `ui/client/src/objects/`, like `ProjectObj`) is one chat: its list of turns (question + answer).
2. It answers questions about the chat: the last turn, the earlier turns, what history to send, is it busy.
3. It makes changes as new data, never in place: add a question, apply one streamed message, end the stream, stop.
4. Each turn holds everything about its own answer (pieces, state, error, tokens), so it all lives in `ChatObj`,
   not in `ChatPanel` state.
5. `ChatObj` has no side effects: it reads plain data and returns new plain data (like `ProjectObj`, plus change methods).
6. The chat store holds only `chats: ChatsById` (plain data), `updateChat(chatId, change)`, `dropChat`, `clearChats`.
   `change` gets the chat's current `ChatObj` and returns new data, so fast stream messages never work on an old copy.
   Example: `updateChat(chatId, (chat) => chat.withMessage(message))`.
7. `ChatPanel` keeps only the stream and Stop handle, and draws the turns with one turn view.

### Details (agreed)

1. A turn (`ChatTurn`) holds: question, answer, tokens, pieces (null until they came), answer state
   (`ChatAnswerStateEnum`), error text, and the sent and prompt pair counts.
2. `ChatObj` methods:
   - reading: `turns`, `lastTurn`, `earlierTurns`, `historyToSend()`, `busy` (last turn is Running).
   - changing (return new plain data): `withQuestion(question, sentPairs)`, `withMessage(message)`
     (pieces, prompt estimate, word, usage, done, error), `withStreamEnd(ok)` (a still Running last turn
     becomes Failed when not ok, else Cut), `withStopped()`.
3. One turn view (`ChatTurnView.tsx`) for every turn, replacing `ChatLastPair` and `ChatPairView`.
   Every turn keeps its pieces and alerts; "older not sent" comes from its own counts; progress only when Running.
4. Naming: "turn" in the client chat code (rename `pairs` to `turns`); "pair" only for what goes to the server (`LlmChatPair`).
5. Extras: move `OllamaTokenCounts` to its own file; drop `answerCount` (the turn index keys the pieces table);
   an error message sets the Error state at once.
6. `ChatPanel` keeps: the stream and Stop handle, ignoring messages and the end of an older stream
   (controller check), and on abort returning early (Stop already set Stopped).

Tests: `ChatObj` gets its own test file. Chat UI tests change only where they read the old store shape or names.
