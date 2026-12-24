import { ExpandMore } from '@mui/icons-material';
import {
  Accordion,
  AccordionDetails,
  AccordionSummary,
  Table,
  TableBody,
  TableCell,
  TableHead,
  TableRow,
  Typography,
} from '@mui/material';
import { useState } from 'react';
import { RagChunk } from '../../api/ServerApi';

export const PIECES_TITLE = 'Doc pieces';

// The doc pieces the RAG found, one row each, in a part that can be folded. It starts folded.
export const ChatPiecesTable = ({
  chunks,
}: {
  chunks: RagChunk[],
}) => {
  const [open, setOpen] = useState(false);
  return (
    <Accordion
      expanded={open}
      onChange={() => setOpen(!open)}
      disableGutters
      elevation={0}
      sx={{
        bgcolor: 'background.paper',
        border: 1,
        borderColor: 'divider',
        borderRadius: 1,
        '&:before': { display: 'none' },
      }}
    >
      <AccordionSummary
        expandIcon={<ExpandMore />}
        sx={{
          minHeight: 0,
          px: 1,
          gap: 0.5,
          flexDirection: 'row-reverse',
          '& .MuiAccordionSummary-content': { my: 0.75 },
          // Right when closed, down when open, like the field tree chevron.
          '& .MuiAccordionSummary-expandIconWrapper': { transform: 'rotate(-90deg)' },
          '& .MuiAccordionSummary-expandIconWrapper.Mui-expanded': { transform: 'none' },
        }}
      >
        <Typography variant="body2">{`${PIECES_TITLE} (${chunks.length})`}</Typography>
      </AccordionSummary>
      <AccordionDetails sx={{ p: 0 }}>
        <Table size="small" stickyHeader>
          <TableHead>
            <TableRow>
              <TableCell>Score</TableCell>
              <TableCell>Source</TableCell>
              <TableCell>Section</TableCell>
              <TableCell>Type</TableCell>
              <TableCell>Excerpt</TableCell>
            </TableRow>
          </TableHead>
          <TableBody>
            {chunks.map((chunk, index) => (
              <TableRow key={index} sx={{ verticalAlign: 'top' }}>
                <TableCell>{chunk.score.toFixed(3)}</TableCell>
                <TableCell sx={{ wordBreak: 'break-all' }}>{chunk.source}</TableCell>
                <TableCell>{chunk.section}</TableCell>
                <TableCell>{chunk.chunk_type}</TableCell>
                <TableCell sx={{ whiteSpace: 'pre-wrap' }}>{chunk.excerpt}</TableCell>
              </TableRow>
            ))}
          </TableBody>
        </Table>
      </AccordionDetails>
    </Accordion>
  );
};
