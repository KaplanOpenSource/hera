// Where the last answer of a chat tab stands; only one at a time.
export enum ChatAnswerStateEnum {
  Idle = 'idle', // No question asked yet in this tab.
  Running = 'running', // The answer is still streaming.
  Done = 'done', // The stream ended with its done message.
  Failed = 'failed', // The call failed.
  Cut = 'cut', // The stream ended with no done or error message.
  Stopped = 'stopped', // The user pressed Stop.
  Error = 'error', // The stream sent an error message.
}
