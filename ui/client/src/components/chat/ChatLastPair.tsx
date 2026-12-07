import { Alert, Box, LinearProgress, Typography } from '@mui/material';
import { RagChunk } from '../../api/ServerApi';
import { ChatTurn } from '../../stores/useChatStore';
import { ANSWER_SX, QUESTION_SX } from './chatPairStyles';
import { ChatAnswerStateEnum } from './ChatAnswerStateEnum';
import { ChatPiecesTable } from './ChatPiecesTable';
import { CUT_TEXT, NO_PIECES_TEXT, OLDER_NOT_SENT_TEXT, SEARCH_FAILED_TEXT, STOPPED_TEXT } from './chatTexts';
import { ChatTurnTokenLine } from './ChatTurnTokenLine';

// The last question with its alerts, doc pieces, answer, token line and progress bar.
export const ChatLastPair = ({
  pair,
  chunks,
  answerCount,
  answerState,
  error,
  olderNotSent,
}: {
  pair: ChatTurn,
  chunks: RagChunk[] | null,
  answerCount: number,
  answerState: ChatAnswerStateEnum,
  error: string | null,
  olderNotSent: boolean,
}) => {
  return (
    <Box>
      <Typography variant="body2" sx={QUESTION_SX}>{pair.question}</Typography>
      {answerState === ChatAnswerStateEnum.Failed && <Alert severity="error">{SEARCH_FAILED_TEXT}</Alert>}
      {answerState === ChatAnswerStateEnum.Error && error && <Alert severity="warning">{error}</Alert>}
      {olderNotSent && <Typography variant="caption" color="text.secondary">{OLDER_NOT_SENT_TEXT}</Typography>}
      {chunks && chunks.length === 0 && <Typography variant="body2">{NO_PIECES_TEXT}</Typography>}
      {chunks && chunks.length > 0 && <ChatPiecesTable key={answerCount} chunks={chunks} />}
      {pair.answer && <Typography variant="body2" sx={ANSWER_SX}>{pair.answer}</Typography>}
      <ChatTurnTokenLine tokens={pair.tokens} />
      {answerState === ChatAnswerStateEnum.Cut && <Alert severity="warning">{CUT_TEXT}</Alert>}
      {answerState === ChatAnswerStateEnum.Stopped && <Typography variant="body2" color="text.secondary">{STOPPED_TEXT}</Typography>}
      {answerState === ChatAnswerStateEnum.Running && <LinearProgress sx={{ mt: 1 }} />}
    </Box>
  );
};
