import { Alert, Box, LinearProgress, Typography } from '@mui/material';
import { ChatTurn } from '../../objects/ChatTurn';
import { ChatAnswerStateEnum } from './ChatAnswerStateEnum';
import { ChatPiecesTable } from './ChatPiecesTable';
import { CUT_TEXT, NO_PIECES_TEXT, OLDER_NOT_SENT_TEXT, SEARCH_FAILED_TEXT, STOPPED_TEXT } from './chatTexts';
import { ChatTurnTokenLine } from './ChatTurnTokenLine';
import { ANSWER_SX, QUESTION_SX } from './chatTurnStyles';

// One turn: the question with its alerts, doc pieces, answer, token line, and progress bar while Running.
export const ChatTurnView = ({
  turn,
}: {
  turn: ChatTurn,
}) => {
  const olderNotSent = turn.promptPairs !== null && turn.promptPairs < turn.sentPairs;
  return (
    <Box>
      <Typography variant="body2" sx={QUESTION_SX}>{turn.question}</Typography>
      {turn.answerState === ChatAnswerStateEnum.Failed && <Alert severity="error">{SEARCH_FAILED_TEXT}</Alert>}
      {turn.answerState === ChatAnswerStateEnum.Error && turn.error && <Alert severity="warning">{turn.error}</Alert>}
      {olderNotSent && <Typography variant="caption" color="text.secondary">{OLDER_NOT_SENT_TEXT}</Typography>}
      {turn.pieces && turn.pieces.length === 0 && <Typography variant="body2">{NO_PIECES_TEXT}</Typography>}
      {turn.pieces && turn.pieces.length > 0 && <ChatPiecesTable chunks={turn.pieces} />}
      {turn.answer && <Typography variant="body2" sx={ANSWER_SX}>{turn.answer}</Typography>}
      <ChatTurnTokenLine tokens={turn.tokens} />
      {turn.answerState === ChatAnswerStateEnum.Cut && <Alert severity="warning">{CUT_TEXT}</Alert>}
      {turn.answerState === ChatAnswerStateEnum.Stopped && <Typography variant="body2" color="text.secondary">{STOPPED_TEXT}</Typography>}
      {turn.answerState === ChatAnswerStateEnum.Running && <LinearProgress sx={{ mt: 1 }} />}
    </Box>
  );
};
