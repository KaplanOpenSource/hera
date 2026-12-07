import { RagChunk } from '../api/ServerApi';
import { ChatAnswerStateEnum } from '../components/chat/ChatAnswerStateEnum';
import { OllamaTokenCounts } from '../components/chat/OllamaTokenCounts';

// One turn's token numbers; the estimates are null until the RAG sent them.
export type ChatTurnTokens = {
  promptEstimate: number | null,
  piecesEstimate: number | null,
  projectEstimate: number | null,
  historyEstimate: number | null,
  liveCount: number, // About one token per word message, so close, not exact
  ollamaCounts: OllamaTokenCounts | null, // Null until Ollama's usage message came
};

// One question and answer in the chat, with all about its answer; only question and answer go to the server.
export type ChatTurn = {
  question: string,
  answer: string,
  tokens: ChatTurnTokens,
  pieces: RagChunk[] | null, // Null until the pieces message came
  answerState: ChatAnswerStateEnum,
  error: string | null, // The error message text; used only with the Error state
  sentPairs: number, // How many earlier pairs were sent
  promptPairs: number | null, // How many the RAG put in the prompt; null until it said
};
