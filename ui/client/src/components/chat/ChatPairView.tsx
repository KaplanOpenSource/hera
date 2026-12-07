import { Box, Typography } from '@mui/material';
import { ChatTurn } from '../../stores/useChatStore';
import { ANSWER_SX, QUESTION_SX } from './chatPairStyles';
import { ChatTurnTokenLine } from './ChatTurnTokenLine';

// One earlier pair: the question, its answer and its token line.
export const ChatPairView = ({
  pair,
}: {
  pair: ChatTurn,
}) => {
  return (
    <Box>
      <Typography variant="body2" sx={QUESTION_SX}>{pair.question}</Typography>
      {pair.answer && <Typography variant="body2" sx={ANSWER_SX}>{pair.answer}</Typography>}
      <ChatTurnTokenLine tokens={pair.tokens} />
    </Box>
  );
};
