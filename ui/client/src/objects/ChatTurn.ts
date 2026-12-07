import { RagChunk } from '../api/ServerApi';
import { ChatAnswerStateEnum } from '../components/chat/ChatAnswerStateEnum';

// The guesses: prompt and its parts from the RAG (null until it sent them), and the live answer count.
export type ChatTokenEstimate = {
  prompt: number | null,
  pieces: number | null,
  project: number | null,
  history: number | null,
  answer: number, // About one token per word message, so close, not exact
};

// The exact counts Ollama sends at the end; prompt is null when Ollama skipped it.
export type ChatTokenReal = {
  prompt: number | null,
  answer: number,
};

// One turn's token numbers.
export type ChatTurnTokens = {
  estimate: ChatTokenEstimate,
  real: ChatTokenReal | null, // Null until Ollama's usage message came
};

// One question and answer in the chat, with all about its answer; only question and answer go to the LLM.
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
